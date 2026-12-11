# Tests for R/statarb_helpers.R
# Run from the repo root:  Rscript tests/test_statarb_helpers.R
suppressPackageStartupMessages({ library(dplyr); library(tibble) })

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(this_file), ".."))
source(file.path(root, "R", "statarb_helpers.R"))

n_pass <- 0; n_fail <- 0
check <- function(name, expr) {
  res <- tryCatch({ force(expr); TRUE }, error = function(e) conditionMessage(e))
  if (isTRUE(res)) { n_pass <<- n_pass + 1; cat("PASS ", name, "\n") }
  else { n_fail <<- n_fail + 1; cat("FAIL ", name, "\n      ", res, "\n") }
}
expect_equal <- function(actual, expected) {
  if (!isTRUE(all.equal(actual, expected))) stop(sprintf("expected %s, got %s",
    paste(format(expected), collapse = ","), paste(format(actual), collapse = ",")))
}

# ── hold_state(): a two-gate latch ─────────────────────────────────────────
cal <- tibble(trading_date = as.Date("2024-01-01") + 0:5, t_idx = 1:6)

gates <- function(absz, entry, exit, dates = cal$trading_date[seq_along(absz)], ticker = "A") {
  tibble(date = dates, ticker = ticker, absz = absz,
         .in_ok = absz >= entry, .out_ok = absz >= exit)
}
held_of <- function(df) df %>% arrange(ticker, date) %>% pull(held)

check("hold_state: exit == entry reproduces the hard gate exactly", {
  absz <- c(0.6, 0.4, 0.7, 0.2, 0.5)
  out <- hold_state(gates(absz, entry = 0.5, exit = 0.5), cal)
  expect_equal(held_of(out), absz >= 0.5)
})

check("hold_state: a name that cleared the entry bar is carried through the band and dropped below the exit bar", {
  out <- hold_state(gates(c(0.6, 0.4, 0.3, 0.2), entry = 0.5, exit = 0.25), cal)
  expect_equal(held_of(out), c(TRUE, TRUE, TRUE, FALSE))
})

check("hold_state: being inside the band is not enough, the entry bar must have been cleared first", {
  out <- hold_state(gates(c(0.3, 0.4, 0.6, 0.3), entry = 0.5, exit = 0.25), cal)
  expect_equal(held_of(out), c(FALSE, FALSE, TRUE, TRUE))
})

check("hold_state: leaving the universe resets the latch", {
  dates <- cal$trading_date[c(1, 2, 4, 5)]          # absent on day 3
  out <- hold_state(gates(c(0.6, 0.4, 0.3, 0.6), entry = 0.5, exit = 0.25, dates = dates), cal)
  expect_equal(held_of(out), c(TRUE, TRUE, FALSE, TRUE))
})

check("hold_state: an NA gate is not held and breaks the run", {
  out <- hold_state(gates(c(0.6, NA, 0.4, 0.6), entry = 0.5, exit = 0.25), cal)
  expect_equal(held_of(out), c(TRUE, FALSE, FALSE, TRUE))
})

check("hold_state: tickers are latched independently", {
  df <- bind_rows(gates(c(0.6, 0.4), entry = 0.5, exit = 0.25, ticker = "A"),
                  gates(c(0.3, 0.3), entry = 0.5, exit = 0.25, ticker = "B"))
  out <- hold_state(df, cal)
  expect_equal(out %>% filter(ticker == "A") %>% arrange(date) %>% pull(held), c(TRUE, TRUE))
  expect_equal(out %>% filter(ticker == "B") %>% arrange(date) %>% pull(held), c(FALSE, FALSE))
})

check("hold_state: returns the input columns plus `held`, gate and scratch columns removed", {
  out <- hold_state(gates(c(0.6, 0.4), entry = 0.5, exit = 0.25), cal)
  expect_equal(sort(names(out)), sort(c("date", "ticker", "absz", "held")))
  expect_equal(nrow(out), 2L)
})

check("hold_state: a weekend (consecutive trading days, non-consecutive dates) does not reset the latch", {
  wk <- tibble(trading_date = as.Date(c("2024-01-05", "2024-01-08", "2024-01-09")), t_idx = 1:3)  # Fri, Mon, Tue
  out <- hold_state(gates(c(0.6, 0.4, 0.3), entry = 0.5, exit = 0.25, dates = wk$trading_date), wk)
  expect_equal(held_of(out), c(TRUE, TRUE, TRUE))
})

check("hold_state: an exit bar of zero holds a name until it leaves the panel", {
  out <- hold_state(gates(c(0.6, 0.1, 0.0, 0.05), entry = 0.5, exit = 0), cal)
  expect_equal(held_of(out), c(TRUE, TRUE, TRUE, TRUE))
})

check("hold_state: a date missing from the calendar is isolated, never carried into", {
  dates <- c(cal$trading_date[1:2], as.Date("2030-01-01"))
  out <- hold_state(gates(c(0.6, 0.4, 0.4), entry = 0.5, exit = 0.25, dates = dates), cal)
  expect_equal(held_of(out), c(TRUE, TRUE, FALSE))
})

check("hold_state: returns rows in the caller's order, not sorted", {
  df <- gates(c(0.6, 0.4, 0.3), entry = 0.5, exit = 0.25)[c(3, 1, 2), ]
  out <- hold_state(df, cal)
  expect_equal(out$date, df$date)
  expect_equal(out$held, c(TRUE, TRUE, TRUE))
})

check("hold_state: a duplicated calendar date is an error, not silently duplicated rows", {
  bad_cal <- bind_rows(cal, cal[2, ])
  res <- tryCatch({ hold_state(gates(c(0.6, 0.4), entry = 0.5, exit = 0.25), bad_cal); "no error" },
                  error = function(e) "error")
  expect_equal(res, "error")
})

# ── rwrtools_uses_api_key(): which auth the installed rwRtools needs ───────
check("rwrtools_uses_api_key: 0.1.x releases use Google auth", {
  expect_equal(rwrtools_uses_api_key("0.1.14"), FALSE)
  expect_equal(rwrtools_uses_api_key("0.1.12"), FALSE)
})
check("rwrtools_uses_api_key: 1.0.0 and later use the API key", {
  expect_equal(rwrtools_uses_api_key("1.0.0"), TRUE)
  expect_equal(rwrtools_uses_api_key("1.2.3"), TRUE)
})

# ── us_tiered_commission_plus_fees(): pass-through fees on top of the broker's commission ──
ib <- list(max_pct_per_order = 0.01, min_dollars_per_order = 0.35, dollars_per_share = 0.0015)
plus_fees <- function(shares, prices, unadj, extra) us_tiered_commission_plus_fees(
  shares, prices, unadj, ib$max_pct_per_order, ib$min_dollars_per_order, ib$dollars_per_share,
  extra_dollars_per_share = extra)

check("plus_fees: zero extra fees reproduces rsims::us_tiered_commission exactly", {
  shares <- c(10, -500, 0, 3000); px <- c(100, 50, 20, 5); un <- c(100, 100, 20, 5)
  expect_equal(plus_fees(shares, px, un, 0),
               rsims::us_tiered_commission(shares, px, un, 0.01, 0.35, 0.0015))
})

check("plus_fees: the default is no extra fees", {
  expect_equal(us_tiered_commission_plus_fees(10, 100, 100, 0.01, 0.35, 0.0015), 0.35)
})

check("plus_fees: an order at the broker minimum pays the minimum plus the fees, not the minimum alone", {
  # 10 shares: commission 1.5c is lifted to the 35c minimum; fees add 10 x 0.3c
  expect_equal(plus_fees(10, 100, 100, 0.003), 0.35 + 10 * 0.003)
})

check("plus_fees: an order above the minimum pays both rates per share", {
  expect_equal(plus_fees(1000, 100, 100, 0.003), 1000 * (0.0015 + 0.003))
})

check("plus_fees: sells are charged like buys", {
  expect_equal(plus_fees(-1000, 100, 100, 0.003), plus_fees(1000, 100, 100, 0.003))
})

check("plus_fees: no trade, no charge", {
  expect_equal(plus_fees(0, 100, 100, 0.003), 0)
})

check("plus_fees: fees are charged on actual shares, counted at the unadjusted price", {
  # 100 split-adjusted shares at $50 are 50 real shares at $100
  expect_equal(plus_fees(100, 50, 100, 0.003), 0.35 + 50 * 0.003)
})

check("plus_fees: the broker's percentage cap does not cap the fees", {
  # 1000 shares at $0.10: commission capped at 1% of $100 = $1, floor not binding
  expect_equal(plus_fees(1000, 0.1, 0.1, 0.003), 1 + 1000 * 0.003)
})

check("plus_fees: a negative fee is an error", {
  res <- tryCatch({ plus_fees(10, 100, 100, -0.001); "no error" }, error = function(e) "error")
  expect_equal(res, "error")
})

cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
if (n_fail > 0) quit(status = 1)
