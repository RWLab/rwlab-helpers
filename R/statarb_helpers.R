# statarb_helpers.R
# Shared utility functions for the stat-arb research notebooks
# Source via: source("https://raw.githubusercontent.com/RWLab/rwlab-helpers/master/R/statarb_helpers.R")
#
# Contains only generic, non-proprietary functions:
#   - Data loading and processing
#   - Portfolio math helpers
#   - Commission presets
#   - Signal gating (a generic two-gate latch; the thresholds stay in the notebooks)
#
# Signal construction, weight calculation, and strategy logic stay in the notebooks.

# ── Data Processing ──────────────────────────────────────────────────────────

#' Flatten raw spread data to bidirectional ticker-level observations
#'
#' Each pair appears twice with opposite z-scores and displacements,
#' so that downstream aggregation naturally considers both legs.
process_raw_spreads <- function(raw_df) {
  df <- raw_df %>%
    mutate(date = as.Date(date)) %>%
    arrange(date, ticker) %>%
    rename("stock1" = ticker)

  # legacy alpha field
  if ("alpha" %in% colnames(df)) {
    df <- rename(df, "displacement" = alpha)
  }

  df_rev <- df %>%
    mutate(.s1 = stock1, .s2 = stock2) %>%
    mutate(
      stock1 = .s2,
      stock2 = .s1,
      zscore = -zscore,
      displacement = -displacement
    ) %>%
    select(-.s1, -.s2)

  df <- bind_rows(df, df_rev) %>%
    filter(stock1 != stock2) %>%
    arrange(date, stock1) %>%
    rename("ticker" = stock1)

  df
}

#' Does the installed rwRtools authenticate by API key?
#'
#' rwRtools 1.0 replaced Google OAuth with Robot Wealth API keys. This file is
#' sourced live from master, so it has to work with either version.
rwrtools_uses_api_key <- function(version = utils::packageVersion("rwRtools")) {
  as.package_version(version) >= "1.0.0"
}

#' Load all stat-arb datasets from the Lab
#'
#' Returns a named list with spreads, prices (with forward returns),
#' acquisitions, and short borrow data.
#'
#' With rwRtools 1.0 or later, authentication is by Robot Wealth API key (see
#' ?rwRtools::rwlab_data_auth) and `local_json_path` is ignored. With 0.1.x it
#' is Google auth: OAuth through rwlab_data_auth(), or a service-account JSON
#' when `local_json_path` is given.
load_statarb_data <- function(pod = "EquityFactors",
                              short_borrow_years = 2020:2026,
                              auth_method = c("auto", "colab", "local"),
                              local_json_path = NULL) {
  auth_method <- match.arg(auth_method)

  # Auth
 if (auth_method == "colab" || (auth_method == "auto" && exists("rwlab_data_auth"))) {
    rwRtools::rwlab_data_auth()
  } else if (!is.null(local_json_path)) {
    if (rwrtools_uses_api_key()) {
      message("load_statarb_data(): `local_json_path` is not used with rwRtools 1.0 or later. ",
              "Authentication is by Robot Wealth API key.")
    } else {
      googleCloudStorageR::gcs_auth(json_file = local_json_path)
    }
  }
  # else: rwRtools 1.0 getters find the API key themselves; 0.1.x assumes
  # gcloud ADC is already configured

  # Load core datasets
  spreads <- rwRtools::load_lab_object(pod = pod, object = "statarb/spreads.feather")
  if ("alpha" %in% colnames(spreads)) {
    spreads <- rename(spreads, "displacement" = alpha)
  }

  prices <- rwRtools::load_lab_object(pod = pod, object = "statarb/prices.feather")
  acquisitions <- rwRtools::load_lab_object(pod = pod, object = "statarb/acquisitions.feather")

  # Short borrow data
  short_borrow <- short_borrow_years %>%
    purrr::map_dfr(~ rwRtools::macro_get_historical_short_sale(year = .x)) %>%
    arrange(date, ticker)

  # Add returns to prices
  prices <- prices %>%
    arrange(date) %>%
    group_by(ticker) %>%
    mutate(
      log_return = log(closeadj / lag(closeadj)),
      fwd_log_return = lead(log_return),
      fwd2_log_return = lead(log_return, 2)
    ) %>%
    ungroup()

  list(
    spreads = spreads,
    prices = prices,
    acquisitions = acquisitions,
    short_borrow = short_borrow
  )
}

# ── Gating ──────────────────────────────────────────────────────────────────

#' Path-dependent hold state from two logical gates (hysteresis)
#'
#' A name is held from the first day it clears the *entry* gate until the first
#' day it fails the *exit* gate. Leaving the panel (a gap in trading days for
#' that ticker) resets it: you cannot hold what the book did not select, and a
#' returning name has to re-qualify on entry. With `.in_ok` equal to `.out_ok`
#' this is an ordinary hard gate, so it is safe to apply unconditionally.
#'
#' Implemented without a per-ticker loop: inside each run of consecutive
#' trading days that clear the exit gate, the name is held from the point the
#' entry gate first fires. A `cumsum` for run ids and a `cummax` within them.
#' An NA gate counts as failing.
#'
#' @param df A data frame with `date`, `ticker` and two logical columns:
#'   `.in_ok` (entry gate cleared today) and `.out_ok` (exit gate cleared
#'   today). Every other column passes through untouched.
#' @param calendar_idx The trading calendar: a data frame with `trading_date`
#'   and an integer `t_idx` (1 for the first trading day, 2 for the next, ...).
#'   It is what tells a weekend apart from a day the ticker was out of the panel.
#' @return `df` with a logical `held` column added and the two gate columns
#'   removed, in the caller's row order. A date absent from `calendar_idx` is
#'   isolated: it is held only if it clears the entry gate itself, and it
#'   carries no state into the next row.
#'
#' @examples
#' \dontrun{
#' ts %>%
#'   mutate(.in_ok  = abs(mean_zscore) >= 0.5,
#'          .out_ok = abs(mean_zscore) >= 0.25) %>%
#'   hold_state(trading_calendar_idx)
#' }
hold_state <- function(df, calendar_idx) {
  stopifnot(all(c("date", "ticker", ".in_ok", ".out_ok") %in% names(df)),
            all(c("trading_date", "t_idx") %in% names(calendar_idx)))
  if (anyDuplicated(calendar_idx$trading_date))
    stop("calendar_idx has duplicated trading_date values; each trading day must appear once")

  df %>%
    ungroup() %>%
    mutate(.row = row_number()) %>%
    left_join(calendar_idx %>% select(trading_date, .t_idx = t_idx),
              by = c("date" = "trading_date")) %>%
    arrange(ticker, .t_idx) %>%
    group_by(ticker) %>%
    mutate(
      .in_ok  = coalesce(.in_ok, FALSE),
      .out_ok = coalesce(.out_ok, FALSE),
      # a run breaks when today fails the exit gate, or yesterday's trading day
      # is not the previous row for this ticker (a gap in the panel, or a date
      # the calendar does not know)
      .brk = !.out_ok | is.na(.t_idx) | is.na(lag(.t_idx)) | (.t_idx - lag(.t_idx)) != 1L,
      .brk = coalesce(.brk, TRUE),
      .run = cumsum(.brk)
    ) %>%
    group_by(ticker, .run) %>%
    mutate(held = .out_ok & cummax(as.integer(.in_ok)) == 1L) %>%
    ungroup() %>%
    arrange(.row) %>%
    select(-.row, -.t_idx, -.brk, -.run, -.in_ok, -.out_ok)
}

# ── Short Borrow Aggregation ────────────────────────────────────────────────

#' Aggregate historical short borrow rates by ticker
#'
#' Returns named vectors for mean, p75, and max borrow rates.
#' Tickers in the universe with no borrow data are filled with the
#' universe mean for each metric.
aggregate_short_borrows <- function(short_borrow, universe_tickers) {
  agg <- short_borrow %>%
    filter(ticker %in% universe_tickers) %>%
    group_by(ticker) %>%
    summarise(
      mean_borrow = mean(-rebate_rate / 100, na.rm = TRUE),
      max_borrow = max(-rebate_rate / 100, na.rm = TRUE),
      p75_borrow = quantile(-rebate_rate / 100, 0.75, na.rm = TRUE),
      p90_borrow = quantile(-rebate_rate / 100, 0.90, na.rm = TRUE),
      .groups = "drop"
    )

  # Fill missing tickers with universe mean
  missing <- setdiff(universe_tickers, agg$ticker)
  if (length(missing) > 0) {
    defaults <- agg %>%
      summarise(
        mean_borrow = mean(mean_borrow, na.rm = TRUE),
        max_borrow = mean(max_borrow, na.rm = TRUE),
        p75_borrow = mean(p75_borrow, na.rm = TRUE),
        p90_borrow = mean(p90_borrow, na.rm = TRUE)
      )
    fill_rows <- tibble(ticker = missing) %>% bind_cols(defaults)
    agg <- bind_rows(agg, fill_rows)

    warning(
      glue::glue(
        "{length(missing)} tickers missing from borrow data, filled with universe mean: ",
        "{paste(missing, collapse = ', ')}"
      )
    )
  }

  list(
    mean = deframe(agg %>% select(ticker, mean_borrow)),
    max = deframe(agg %>% select(ticker, max_borrow)),
    p75 = deframe(agg %>% select(ticker, p75_borrow)),
    p90 = deframe(agg %>% select(ticker, p90_borrow))
  )
}

# ── Simulation Helpers ───────────────────────────────────────────────────────

#' Sort the asset columns of a wide simulation matrix
#'
#' `rsims::min_commission_backtest()` sorts `short_borrow_costs` by name and then
#' applies it *positionally* to the asset columns. But `tidyr::pivot_wider()` names
#' columns in order of FIRST APPEARANCE, so any ticker that had not listed on the
#' first date of the simulation lands out of alphabetical order — and every asset
#' after it receives a different ticker's borrow rate. On a US equity universe
#' starting in 2020 that is most of the book, with a mean error of several hundred
#' basis points of annual borrow cost.
#'
#' Apply this to the weights, adjusted-price and unadjusted-price matrices — all
#' three, so they stay consistent with each other — before calling the backtest.
#' It is a no-op under a future rsims that matches borrow costs by name.
#'
#' @param m A wide matrix whose first column is `date` and whose remaining columns
#'   are tickers.
#' @return `m` with the asset columns in `sort()` order. `sort()` deliberately, to
#'   match the function rsims itself calls, so the two agree in any locale.
#'
#' @examples
#' \dontrun{
#' sim_wts <- sort_asset_cols(sim_wts)
#' sim_prices <- sort_asset_cols(sim_prices)
#' sim_unadjprices <- sort_asset_cols(sim_unadjprices)
#' }
sort_asset_cols <- function(m) {
  if (!"date" %in% colnames(m)) stop("`m` must have a `date` column")
  m[, c("date", sort(setdiff(colnames(m), "date"))), drop = FALSE]
}

#' Check the matrices and borrow vector handed to a backtest line up
#'
#' Cheap guard against the class of error `sort_asset_cols()` fixes: the three
#' matrices must share a column order, and every asset must have a borrow rate.
#'
#' @param prices,unadjusted_prices,target_weights Wide matrices, `date` first.
#' @param short_borrow_costs Optional named vector of borrow rates.
#' @return Invisibly `TRUE`; errors with a specific message otherwise.
check_sim_alignment <- function(prices, unadjusted_prices, target_weights,
                                short_borrow_costs = NULL) {
  if (!identical(colnames(prices), colnames(unadjusted_prices)))
    stop("`prices` and `unadjusted_prices` have different column orders")
  if (!identical(colnames(prices), colnames(target_weights)))
    stop("`prices` and `target_weights` have different column orders")

  tickers <- setdiff(colnames(prices), "date")
  if (!identical(tickers, sort(tickers)))
    warning("asset columns are not in sorted order; rsims applies name-sorted ",
            "short_borrow_costs positionally. See sort_asset_cols().")

  if (!is.null(short_borrow_costs)) {
    missing <- setdiff(tickers, names(short_borrow_costs))
    if (length(missing) > 0)
      stop(length(missing),
           if (length(missing) == 1) " asset has" else " assets have",
           " no borrow rate: ", paste(utils::head(missing, 10), collapse = ", "),
           if (length(missing) > 10) ", ..." else "")
  }
  invisible(TRUE)
}

#' Iterative weight capping preserving long/short balance
#'
#' Caps absolute weights at max_weight while maintaining the original
#' gross exposure on each side (long/short) via iterative rescaling.
apply_max_weight_ls <- function(df, max_weight = 0.05, max_iter = 20) {
  for (i in seq_len(max_iter)) {
    if (!any(abs(df$weight) > max_weight + 1e-9, na.rm = TRUE)) break

    df <- df %>%
      mutate(side = sign(weight)) %>%
      filter(side != 0) %>%
      group_by(date, side) %>%
      mutate(
        original_gross = sum(abs(weight)),
        capped = sign(weight) * pmin(abs(weight), max_weight),
        weight = capped * original_gross / sum(abs(capped))
      ) %>%
      ungroup() %>%
      bind_rows(df %>% filter(sign(weight) == 0))
  }

  if (any(abs(df$weight) > max_weight + 1e-9, na.rm = TRUE)) {
    warning("Max iterations reached, some weights still exceed cap")
  }

  df %>% arrange(date, ticker)
}

#' Calculate annualised Sharpe ratio from rsims backtest results
calc_sharpe <- function(backtest_results, capitalise_profits = TRUE, initial_cash = 0) {
  if(capitalise_profits == FALSE & initial_cash == 0) {
    stop("If capitalise_profits is FALSE, initial_cash must be > 0.")
  }

  if(capitalise_profits == TRUE) {
    sharpe <- backtest_results %>%
      rsims::calc_port_returns() %>%
      summarise(
        ann_return = 252 * mean(returns, na.rm = TRUE),
        ann_vol = sqrt(252) * sd(returns, na.rm = TRUE),
        sharpe = ann_return / ann_vol
      ) %>%
      pull(sharpe)
    
    return(sharpe)
  } else {
    sharpe <- backtest_results %>%
      group_by(date) %>%
      summarise(port_value = sum(exposure)) %>%
      mutate(port_return = (port_value - lag(port_value))/initial_cash) %>%
      summarise(
        port_annualised_return = mean(port_return, na.rm = TRUE)*trading_days_per_year,
        port_vol = sd(port_return, na.rm = TRUE)*sqrt(trading_days_per_year),
        sharpe = sqrt(trading_days_per_year)* mean(port_return, na.rm = TRUE)/sd(port_return, na.rm = TRUE)
      ) %>% 
      pull(sharpe)

      return(sharpe)
  }
    
}

#' Extract NAV time series from rsims backtest results
append_nav_to_bt_results <- function(bt_results_df) {
  port_nav <- bt_results_df %>%
    select(date, exposure, ticker) %>%
    group_by(date) %>%
    summarise(exposure = sum(exposure, na.rm = TRUE), .groups = "drop") %>%
    mutate(ticker = "NAV")

  bt_results_df %>%
    select(date, exposure, ticker) %>%
    bind_rows(port_nav) %>%
    arrange(date)
}

# ── Commission Presets ───────────────────────────────────────────────────────

commissions_cost_free <- list(
  fun = rsims::us_tiered_commission,
  max_pct_per_order = 0.0,
  min_dollars_per_order = 0.0,
  dollars_per_share = 0.0
)

commissions_ib_tiered_high <- list(
  fun = rsims::us_tiered_commission,
  max_pct_per_order = 0.01,
  min_dollars_per_order = 0.35,
  dollars_per_share = 0.0035
)

commissions_ib_tiered_mid <- list(
  fun = rsims::us_tiered_commission,
  max_pct_per_order = 0.01,
  min_dollars_per_order = 0.35,
  dollars_per_share = 0.0015
)

commissions_ib_tiered_low <- list(
  fun = rsims::us_tiered_commission,
  max_pct_per_order = 0.01,
  min_dollars_per_order = 0.35,
  dollars_per_share = 0.0005
)

commissions_ib_fixed <- list(
  fun = rsims::us_tiered_commission,
  max_pct_per_order = 0.01,
  min_dollars_per_order = 1.0,
  dollars_per_share = 0.005
)

#' Broker commission plus pass-through fees charged per share
#'
#' `rsims::us_tiered_commission()` models the broker's own commission: a rate
#' per share with a per-order minimum and a percentage cap. Exchange fees (the
#' closing auction, for one), regulatory fees and clearing fees are billed on
#' top of that, and the broker's minimum does not absorb them. Folding them into
#' `dollars_per_share` loses them on every order that sits at the minimum, which
#' for a small sleeve is most orders. This charges them separately.
#'
#' A drop-in `commission_fun` for `rsims::min_commission_backtest()`, which
#' passes any extra named argument straight through:
#'
#'   min_commission_backtest(..., commission_fun = us_tiered_commission_plus_fees,
#'     max_pct_per_order = 0.01, min_dollars_per_order = 0.35,
#'     dollars_per_share = 0.0015, extra_dollars_per_share = 0.003)
#'
#' With `extra_dollars_per_share = 0` it returns exactly what
#' `rsims::us_tiered_commission()` returns.
#'
#' The fees are charged on actual shares, counted at the unadjusted price the
#' same way the commission is. One flat rate on buys and sells alike is an
#' approximation: some fees fall on sells only, and some are set on trade value
#' rather than share count.
#'
#' @param shares_traded,prices,unadjprices,max_pct_per_order,min_dollars_per_order,dollars_per_share
#'   As for `rsims::us_tiered_commission()`.
#' @param extra_dollars_per_share Pass-through fees in dollars per share traded
#'   (0.003 is 0.3 cents). Not subject to the minimum or the cap.
us_tiered_commission_plus_fees <- function(shares_traded, prices, unadjprices,
                                           max_pct_per_order, min_dollars_per_order,
                                           dollars_per_share, extra_dollars_per_share = 0) {
  if (!is.numeric(extra_dollars_per_share) || length(extra_dollars_per_share) != 1 ||
      is.na(extra_dollars_per_share) || extra_dollars_per_share < 0)
    stop("extra_dollars_per_share must be a single non-negative number, in dollars per share")

  commission <- rsims::us_tiered_commission(
    shares_traded, prices, unadjprices,
    max_pct_per_order, min_dollars_per_order, dollars_per_share
  )
  actual_shares <- abs(shares_traded * prices) / unadjprices
  commission + actual_shares * extra_dollars_per_share
}
