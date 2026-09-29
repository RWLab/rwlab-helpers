# Shared helpers for emitting strategy-definition artefacts.
#
# Not strategy-specific. Every implementation notebook needs these, and every
# one of them getting its own copy is how they drift apart - which is not
# hypothetical: two notebooks computed NAV returns the wrong way for months
# because each had its own version of four lines.
#
#   source("https://raw.githubusercontent.com/RWLab/rwlab-helpers/master/R/artefact_helpers.R")

#' Daily returns from a NAV series, matched to the sizing mode
#'
#' **This is the function that exists because getting it wrong is silent.**
#'
#' `capitalise_profits` and the return calculation are a matched pair. Either
#' both compound or neither does:
#'
#' - `TRUE`: positions are sized off the *current* portfolio value, so the book
#'   compounds and log returns are the right measure.
#' - `FALSE`: positions are sized off *starting* capital and never grow. A given
#'   day's P&L is a fixed fraction of that starting capital, so the return is
#'   P&L over the first day's value. Returns then add rather than compound, and
#'   summing them over a year gives that year's return on capital.
#'
#' Use log returns under constant-dollar sizing and the volatility comes out low
#' by roughly the average of `initial_cash / nav`. Over a sample where the NAV
#' triples, that is a factor of about 0.6 - which is what happened to the bond
#' turn-of-month and equity-bond reversion artefacts, discovered 25 Sep 2026.
#' Anything sized off the resulting `native_vol` runs hot by the same factor,
#' and nothing anywhere throws an error.
#'
#' @param exposure Portfolio value per day, ordered by date
#' @param capitalise_profits Logical. The same value passed to the backtest
#' @return Numeric vector of daily returns, first element NA
#' @examples
#' nav %>% mutate(returns = nav_returns(exposure, capitalise_profits))
nav_returns <- function(exposure, capitalise_profits) {
  if (!is.logical(capitalise_profits) || length(capitalise_profits) != 1 ||
      is.na(capitalise_profits)) {
    stop("capitalise_profits must be a single TRUE or FALSE. Passing the wrong ",
         "one, or forgetting it, changes every volatility this artefact reports.")
  }
  if (capitalise_profits) {
    log(exposure / dplyr::lag(exposure))
  } else {
    (exposure - dplyr::lag(exposure)) / dplyr::first(exposure)
  }
}


#' Gross return stream, where a tidy price frame happens to be at hand
#'
#' Yesterday's weight times today's return, summed across instruments.
#'
#' **Not what the notebooks call.** They use `strategy_return_stream()`, which
#' needs only the nav. This exists because a gross stream is the better input
#' where it is cheap to produce, and because the consumer-side check in
#' `policy/sizing` does exactly this computation - keeping the reference
#' implementation here means the two cannot drift.
#'
#' Computed from weights and prices rather than from the simulated NAV, which
#' is deliberate: a weight-times-return sum contains no NAV, so there is no
#' `capitalise_profits` pair to get wrong. It is also exactly what a consumer
#' would derive for themselves, so shipping it is shipping the derivation rather
#' than a second opinion.
#'
#' **Flat days are zeros, not absent rows.** The weights parquet drops zero
#' weights, so a sparse sleeve appears there on a minority of dates. A stream
#' that copied that convention would be measured over in-market days only, and
#' its volatility would come out far too high - 14.1% against a true 7.1% for
#' bond turn-of-month. A day holding nothing earned nothing, and that zero
#' belongs in the variance.
#'
#' @param df Frame with one row per date per instrument, carrying an adjusted
#'   price and the final weight actually simulated
#' @param strategy_id Written into the output
#' @param price_col,weight_col Column names, as strings
#' @return Frame of date, gross_return, strategy_id
gross_return_stream <- function(df,
                                strategy_id,
                                price_col  = "closeadjusted",
                                weight_col = "constrained_weight") {
  for (nm in c("date", "ticker", price_col, weight_col)) {
    if (!nm %in% names(df)) stop(sprintf("gross_return_stream: no column '%s'", nm))
  }

  per_day <- df %>%
    dplyr::rename(.px = dplyr::all_of(price_col), .w = dplyr::all_of(weight_col)) %>%
    dplyr::group_by(ticker) %>%
    dplyr::arrange(date, .by_group = TRUE) %>%
    dplyr::mutate(
      .ret  = .px / dplyr::lag(.px) - 1,
      # The weight held through today is the one set yesterday. Using today's
      # credits the strategy with knowing the return before it sized for it.
      .lagw = dplyr::lag(.w)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(.ret), !is.na(.lagw)) %>%
    dplyr::group_by(date) %>%
    dplyr::summarise(gross_return = sum(.lagw * .ret), .groups = "drop")

  df %>%
    dplyr::distinct(date) %>%
    dplyr::arrange(date) %>%
    dplyr::filter(date > min(date)) %>%          # no prior weight on day one
    dplyr::left_join(per_day, by = "date") %>%
    dplyr::mutate(
      gross_return = dplyr::coalesce(gross_return, 0),
      strategy_id  = strategy_id
    )
}


#' Does native_vol agree with the sleeve's own published weights?
#'
#' The conformance check that was missing. `native_vol` comes from the simulated
#' NAV and is net of costs; the stream is gross. They are not identical, but
#' costs are small and nearly deterministic, so the two should agree closely.
#'
#' A large gap means one of them is computed wrong, and historically it has been
#' the NAV one. Both numbers are already in the artefact bundle, so this needs
#' nothing external and can run every time an artefact is written.
#'
#' @param native_vol The annualised volatility about to be written
#' @param stream Output of `gross_return_stream()`
#' @param tolerance Fractional disagreement tolerated before warning
#' @return The ratio, invisibly. Warns when it is outside tolerance
check_vol_agreement <- function(native_vol, stream, tolerance = 0.10,
                                trading_days = 252) {
  stream_vol <- stats::sd(stream$gross_return, na.rm = TRUE) * sqrt(trading_days)
  ratio <- native_vol / stream_vol

  cat(sprintf("native_vol (from NAV, net)  : %.2f%%\n", 100 * native_vol))
  cat(sprintf("stream vol (from weights)   : %.2f%%\n", 100 * stream_vol))
  cat(sprintf("ratio                       : %.3f\n", ratio))

  if (!is.finite(ratio) || abs(ratio - 1) > tolerance) {
    warning(sprintf(paste0(
      "native_vol and the weight-derived volatility disagree by %.0f%%.\n",
      "  The usual cause is the NAV return calculation not matching ",
      "capitalise_profits.\n",
      "  Use nav_returns(exposure, capitalise_profits) rather than hand-rolling it.\n",
      "  Every position sized off this native_vol will run hot or cold by this factor."),
      100 * abs(ratio - 1)), call. = FALSE)
  }
  invisible(ratio)
}


#' The sleeve's daily return stream, for the artefact bundle
#'
#' Takes the `nav` frame every implementation notebook already builds, and emits
#' `date`, `net_return`, `strategy_id`.
#'
#' **Net of costs, and named so.** Gross would be marginally better for sizing,
#' but deriving it needs a price for every instrument and the notebooks disagree
#' about what their price frame is called and what is in it. Net is uniformly
#' available, and for the two things the portfolio step uses this for -
#' volatility and correlation - the difference is immaterial: costs are small and
#' close to deterministic. For the *level* of returns the difference is not
#' immaterial, which is why the column says `net_return` rather than `return`.
#'
#' The returns must already have been computed with `nav_returns()`, or this
#' inherits whatever mistake was made there.
#'
#' **Why ship it at all**, when returns derive from weights and prices: because a
#' consumer may not have the prices. Rebuilding a stat arb stream needs 489 names
#' from a pod a member sizing their portfolio has no reason to hold. See
#' artefact-spec.md, "Amended 25 Sep 2026".
#'
#' @param nav The notebook's nav frame, carrying `date` and `returns`
#' @param strategy_id Written into the output
#' @return Frame of date, net_return, strategy_id
strategy_return_stream <- function(nav, strategy_id) {
  for (nm in c("date", "returns")) {
    if (!nm %in% names(nav)) stop(sprintf("strategy_return_stream: no column '%s' in nav", nm))
  }
  out <- nav %>%
    dplyr::arrange(date) %>%
    dplyr::filter(is.finite(returns)) %>%
    dplyr::transmute(date, net_return = returns, strategy_id = strategy_id)

  if (nrow(out) < 30) {
    warning(sprintf("strategy_return_stream: only %d usable rows for %s", nrow(out), strategy_id),
            call. = FALSE)
  }
  out
}


#' Write the return stream next to the definition and the weights
#'
#' @return The path written, invisibly
write_returns_artefact <- function(stream, strategy_id, out_dir) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(out_dir, paste0(strategy_id, "_returns.parquet"))
  arrow::write_parquet(stream, path)
  cat(sprintf("Returns: %s rows -> %s\n",
              format(nrow(stream), big.mark = ","), path))
  invisible(path)
}
