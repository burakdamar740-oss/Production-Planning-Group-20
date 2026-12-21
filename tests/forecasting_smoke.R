# Run from the project root: Rscript tests/forecasting_smoke.R
source("R/moving_average.R")
source("R/quick_seasonal.R")
equal <- function(a, b) stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b))))
y <- rep(c(80, 100, 120, 100), 3)
fit <- quick_seasonal_fit(y, 4, 4)
equal(fit$factors, c(.8, 1, 1.2, 1))
equal(fit$future, c(80, 100, 120, 100))
equal(fit$metrics, c(0, 0, 0))
stopifnot(fit$n_used == 8L)
partial <- quick_seasonal_fit(c(y, 80), 4, 3)
equal(partial$future, c(100, 120, 100))
manual <- quick_seasonal_fit(y, 4, 4, c(8, 10, 12, 10), 100)
equal(manual$future, fit$future)
stopifnot(inherits(try(quick_seasonal_fit(y, 4, 4, c(1, 2), 100),
                      silent = TRUE), "try-error"))
z <- c(10, 12, 8, 15, 11, 13)
ma <- ma_auto(z, 3, "MAD")
for (k in 1:3) {
  pred <- ma_forecast(z, k)
  equal(ma$comparison_table$MAD[k], mean(abs(z[4:6] - pred[4:6])))
}
stopifnot(ma$metrics$n_used == 3L)
cat("Forecasting smoke tests passed.\n")
