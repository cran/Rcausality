## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.width = 7.5, fig.height = 4.6, fig.align = "center", out.width = "100%",
                      dev = if (requireNamespace("svglite", quietly = TRUE)) "svglite" else
                        if (isTRUE(capabilities("cairo"))) "svg" else "png")
library(Rcausality)
# Long-running results are precomputed and shipped in vignettes/precomputed/;
# the code shown is exactly the code that produced them.
# Sys.setenv(RCAUSALITY_RECOMPUTE = "true") recomputes everything.
.pre <- function(name, expr) {
  f <- file.path("precomputed", paste0(name, ".rds"))
  if (file.exists(f) && !identical(Sys.getenv("RCAUSALITY_RECOMPUTE"), "true")) return(readRDS(f))
  v <- expr
  dir.create("precomputed", showWarnings = FALSE)
  saveRDS(v, f, compress = "xz")
  v
}
has_ranger <- requireNamespace("ranger", quietly = TRUE)

## ----ty-----------------------------------------------------------------------
set.seed(1); n <- 300
x <- cumsum(rnorm(n))                                 # a random walk
y <- numeric(n); for (t in 3:n) y[t] <- y[t - 1] + 0.6 * (x[t - 1] - x[t - 2]) + rnorm(1)
r_ty <- rcausality(x, y, method = "toda_yamamoto", method_args = list(d_max = 1))
r_ty$pairs[, c("cause", "effect", "lag", "statistic", "df1", "df2", "p_value", "significant")]

## ----spectral, fig.height = 6, fig.cap = "Spectral Granger causality. Top: Geweke's measure per frequency (dotted: the time-domain measure). Bottom: pointwise Breitung-Candelon tests; shaded: frequency bands with causality at the 5 % level."----
set.seed(2); n <- 600; x <- rnorm(n); y <- numeric(n)
for (t in 3:n) y[t] <- 0.3 * y[t - 1] + 0.4 * (x[t - 1] + x[t - 2]) + rnorm(1)
gs <- granger_spectral(x, y, lag = 3)
gs
plot(gs)

## ----dp-----------------------------------------------------------------------
lg <- sim_logistic(500, "x_to_y", seed = 1)
rcausality(lg, method = "granger")$classes[, c("var1", "var2", "class")]
r_dp <- rcausality(lg, method = "diks_panchenko", seed = 1)
r_dp$pairs[, c("cause", "effect", "statistic", "effect_size", "p_value", "significant")]

## ----rf, eval = has_ranger----------------------------------------------------
r_rf <- .pre("ext-rf", rcausality(lg, method = "rf_granger", lag = 1, n_perm = 99, seed = 1,
                                  method_args = list(num_trees = 200, folds = 5)))
r_rf$pairs[, c("cause", "effect", "statistic", "p_value", "significant")]
r_rf$extra[, c("cause", "effect", "oob_gain", "oos_gain", "vi_cause", "shadow_hit")]

## ----minn---------------------------------------------------------------------
d14 <- sim_var(14, n_series = 3, seed = 6)       # 14 observations, 3 series
r_m <- rcausality(d14, conditional = TRUE, lag = 3, method = "bayes_granger", prior = "minnesota",
                  control = bayes_control(n_iter = 500), seed = 1)
r_m$pairs[, c("cause", "effect", "lag", "bf10", "post_prob", "evidence")]

## ----minn-sim-----------------------------------------------------------------
sim_short <- function(n, coupling) {
  B <- diag(0.5, 4); B[2, 1] <- coupling; B[3, 4] <- 0.3
  X <- matrix(0, n + 100, 4); E <- matrix(rnorm((n + 100) * 4), n + 100)
  for (t in 2:(n + 100)) X[t, ] <- B %*% X[t - 1, ] + E[t, ]
  X <- X[-(1:100), ]; colnames(X) <- c("x", "y", "z1", "z2")
  g <- rcausality(X[, 1], X[, 2:4], directions = "forward", conditional = TRUE, lag = 2)$pairs[1, ]
  bic <- rcausality(X[, 1], X[, 2:4], directions = "forward", conditional = TRUE, lag = 2,
                    method = "bayes_granger", prior = "bic")$pairs$bf10[1]
  m <- bayes_granger(X[, 2], X[, 1], X[, 3:4], lag = 2,
                     control = bayes_control(prior = "minnesota", n_iter = 4, chains = 1))
  c(`F test (p < 0.05)` = isTRUE(g$p_value < 0.05), `BIC Bayes factor > 3` = isTRUE(bic > 3),
    `Minnesota Bayes factor > 3` = m$bf10 > 3)
}
short <- .pre("ext-short", {
  set.seed(1)
  do.call(rbind, lapply(c(15, 20, 30, 50, 100), function(n) {
    pw <- rowMeans(replicate(300, sim_short(n, 0.4))); fp <- rowMeans(replicate(300, sim_short(n, 0)))
    data.frame(n = n, rule = names(pw), power = pw, false_positive = fp, row.names = NULL)
  }))
})

## ----minn-plot, fig.height = 4, fig.cap = "Short series, conditional test in a four-series VAR: power (left) and false-positive rate (right) of the F test, the BIC Bayes factor and the hierarchical Minnesota Bayes factor."----
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
cols <- c("#555555", "#B2403A", "#2B5C8A"); rules <- unique(short$rule)
for (what in c("power", "false_positive")) {
  plot(NA, xlim = range(short$n), ylim = if (what == "power") c(0, 1) else c(0, 0.4), log = "x",
       xlab = "series length n", ylab = if (what == "power") "power" else "false-positive rate",
       main = if (what == "power") "Power (coupling 0.4)" else "False positives (no coupling)", font.main = 2, cex.main = 0.9)
  if (what != "power") abline(h = 0.05, lty = 3, col = "grey50")
  for (i in seq_along(rules)) { s <- short[short$rule == rules[i], ]; lines(s$n, s[[what]], col = cols[i], lwd = 2, type = "b", pch = 16) }
  if (what == "power") legend("bottomright", rules, col = cols, lwd = 2, pch = 16, bty = "n", cex = 0.75)
}
par(op)

## ----panel, fig.height = 2.6, fig.cap = "Links by unit (stars: after the false-discovery-rate correction) and at the two panel levels."----
pd <- sim_panel(n_units = 30, n_time = 15, scenario = "x_to_y", seed = 1)
pg <- rcausality(pd, id = "unit", time = "time", seed = 1)
pg
plot(pg)

## ----placebo, fig.height = 4, fig.cap = "Left: number of links in placebo data (independent circular shifts of every series; red: the data). Right: evidence and placebo p value of every link."----
d3 <- sim_var(300, n_series = 3, seed = 2)
attr(d3, "adjacency")                               # the true links
r3 <- rcausality(d3)
pl <- .pre("ext-placebo", placebo_test(r3, n_placebo = 199, reverse = TRUE, seed = 1))
pl
plot(pl)

## ----robust, fig.height = 3.6, fig.cap = "Robustness grid: green = the link is declared under the setting."----
rb <- .pre("ext-robust", robustness(r3, lags = 1:3, adjust = c("holm", "BH", "none"), n_sub = 20,
                                    methods = c("toda_yamamoto", "diks_panchenko", "te"), seed = 1))
rb
plot(rb)

## ----fcmp, fig.height = 4, fig.cap = "Out-of-sample RMSE gain of the forecast models built from the links of each method, relative to the own-lags model."----
fcmp <- .pre("ext-fcmp", forecast_compare(d3, methods = c("granger", "bayes_granger", "toda_yamamoto", "te"),
                                          n_perm = 200, seed = 1))
fcmp
plot(fcmp)

## ----fc-bvar, fig.height = 4.5, fig.cap = "Forecasts of a short series from the Minnesota-prior model (posterior-predictive intervals)."----
ds <- sim_var(60, "x_to_y", seed = 2)
fb <- predict(rcausality(ds), h = 6, model = "bvar", n_sim = 500, holdout = 0.25)
fb
plot(fb, n_last = 30)

## ----par----------------------------------------------------------------------
same <- .pre("ext-par", {
  if (.Platform$OS.type != "windows" && parallel::detectCores() >= 2) {
    t1 <- system.time(a <- placebo_test(r3, n_placebo = 200, seed = 7, cores = 1))[["elapsed"]]
    t2 <- system.time(b <- placebo_test(r3, n_placebo = 200, seed = 7, cores = 2))[["elapsed"]]
    list(identical = identical(a$links, b$links), seconds = c(`1 core` = t1, `2 cores` = t2))
  } else NULL
})
same

