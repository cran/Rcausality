## ----setup, include = FALSE---------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.width = 7.5, fig.height = 4.6, fig.align = "center", out.width = "100%",
                      dev = if (requireNamespace("svglite", quietly = TRUE)) "svglite" else
                        if (isTRUE(capabilities("cairo"))) "svg" else "png")
library(Rcausality)
# Long-running results (benchmarks, method comparisons) are precomputed and
# shipped in vignettes/precomputed/ so that the vignette builds in about a
# minute; the code shown is exactly the code that produced them.
# Sys.setenv(RCAUSALITY_RECOMPUTE = "true") recomputes everything.
.pre <- function(name, expr) {
  f <- file.path("precomputed", paste0(name, ".rds"))
  if (file.exists(f) && !identical(Sys.getenv("RCAUSALITY_RECOMPUTE"), "true")) return(readRDS(f))
  v <- expr
  dir.create("precomputed", showWarnings = FALSE)
  saveRDS(v, f, compress = "xz")
  v
}

## ----data, fig.height = 3.8, fig.cap = "Two simulated AR(1) series; x drives y with one lag (sim_var, scenario x_to_y)."----
d <- sim_var(400, "x_to_y", seed = 1)
plot_series(d, n_last = 200, main = "sim_var(400, 'x_to_y')")

## ----granger------------------------------------------------------------------------------------------------
r <- rcausality(d)          # Granger causality (F test); lag order chosen by BIC
r

## ----summary------------------------------------------------------------------------------------------------
summary(r)
as.data.frame(r)[, c("cause", "effect", "lag", "statistic", "p_adj", "effect_size", "r2_gain", "significant")]
as.matrix(r, "p_adj")      # cause (rows) -> effect (columns)

## ----network-data, fig.height = 5, fig.cap = "A four-variable VAR network (sim_var with n_series = 4)."-----
net <- sim_var(500, n_series = 4, seed = 42)
attr(net, "adjacency")         # TRUE where row -> column in the simulation
plot_series(net, n_last = 150)

## ----network------------------------------------------------------------------------------------------------
rn <- rcausality(net)
rn$classes[, c("var1", "var2", "relation", "p_adj_12", "p_adj_21")]

## ----plots, dev = "png", dpi = 110, fig.width = 9, fig.height = 8.5, fig.cap = "plot(rn, 'all'): causal network, causal matrix, lag scan and joint embedding."----
plot(rn, "all")

## ----lags, fig.height = 4.2, fig.cap = "Lag scan: F statistic of every directed pair against the candidate lag."----
plot(rn, "lags")

## ----blocks-------------------------------------------------------------------------------------------------
rcausality(net[, 1:2], net[, 3:4], directions = "forward")$pairs[, c("cause", "effect", "lag", "p_adj", "significant")]

## ----conditional--------------------------------------------------------------------------------------------
rcausality(net, conditional = TRUE)$classes[, c("var1", "var2", "relation")]

## ----compare, eval = FALSE----------------------------------------------------------------------------------
# nl <- sim_nonlinear(500, "x_to_y", seed = 2)
# cm <- compare_methods(nl, methods = c("granger", "cmi", "te", "rf_granger"), seed = 1)
# cm
# plot(cm)

## ----compare-run, echo = FALSE, fig.height = 3.2, fig.cap = "compare_methods(): verdict of every method per pair with the majority consensus."----
nl <- sim_nonlinear(500, "x_to_y", seed = 2)
cm <- .pre("compare", suppressWarnings(compare_methods(nl, methods = c("granger", "cmi", "te", "rf_granger"), seed = 1)))
cm
plot(cm)

## ----logistic, fig.height = 3.8, fig.cap = "Coupled logistic maps (x drives y)."----------------------------
lg <- sim_logistic(500, "x_to_y", seed = 2)
plot_series(lg, n_last = 120)

## ----embedding, dev = "png", dpi = 110, fig.height = 4.2, fig.cap = "Delay embeddings: the driver x on its own (left) and the joint state (x[t-1], y[t], x[t]) (right)."----
op <- par(mfrow = c(1, 2)); plot_embedding(lg$x, m = 2); plot_embedding(lg$x, lg$y); par(op)

## ----compare-det--------------------------------------------------------------------------------------------
cd <- compare_methods(lg, methods = c("granger", "te", "ccm"), seed = 1,
                      args = list(te = list(method_args = list(reference = "circular"))))
cd$table

## ----ccm, fig.height = 4.2, fig.cap = "Convergent cross mapping: the skill of predicting x from the embedding of y rises with the library size (y 'knows' x because x drives it)."----
rc <- rcausality(lg, method = "ccm", seed = 1)
plot(rc, "lags")

## ----common, eval = FALSE-----------------------------------------------------------------------------------
# set.seed(5); n <- 400
# e1 <- rnorm(n); e2 <- 0.8 * e1 + 0.6 * rnorm(n)        # correlated innovations: a common shock within the period
# cc <- data.frame(x = as.numeric(stats::filter(e1, 0.5, "recursive")),
#                  y = as.numeric(stats::filter(e2, 0.5, "recursive")))
# rcc <- rcausality(cc, method = "cmi_lag", seed = 1)
# rcc

## ----common-run, echo = FALSE-------------------------------------------------------------------------------
set.seed(5); n <- 400
e1 <- rnorm(n); e2 <- 0.8 * e1 + 0.6 * rnorm(n)
cc <- data.frame(x = as.numeric(stats::filter(e1, 0.5, "recursive")),
                 y = as.numeric(stats::filter(e2, 0.5, "recursive")))
rcc <- .pre("common", rcausality(cc, method = "cmi_lag", seed = 1))
rcc

## ----common-plot, fig.height = 4, fig.cap = "Common driver: no directed link, but contemporaneous dependence given both pasts."----
plot(rcc, "both")

## ----compare-table, eval = FALSE----------------------------------------------------------------------------
# sets <- list(VAR = sim_var(400, "x_to_y", seed = 1), logistic = lg, common_driver = cc)
# meths <- c("granger", "cmi", "cmi_lag", "te")
# tab <- t(sapply(sets, function(s) compare_methods(s, methods = meths, seed = 1, lag = 1)$table[1, meths]))
# tab <- as.data.frame(tab); tab$truth <- c("x_to_y", "x_to_y", "common_cause"); tab

## ----compare-table-run, echo = FALSE------------------------------------------------------------------------
tab <- .pre("compare-table", {
  sets <- list(VAR = sim_var(400, "x_to_y", seed = 1), logistic = lg, common_driver = cc)
  meths <- c("granger", "cmi", "cmi_lag", "te")
  tab <- t(sapply(sets, function(s) compare_methods(s, methods = meths, seed = 1, lag = 1)$table[1, meths]))
  tab <- as.data.frame(tab); tab$truth <- c("x_to_y", "x_to_y", "common_cause"); tab
})
tab

## ----benchmark, eval = FALSE--------------------------------------------------------------------------------
# bm <- benchmark_methods(methods = c("granger", "cmi", "te"), scenarios = c("x_to_y", "bidirectional", "independent"),
#                         simulator = sim_var, n = 300, reps = 10, seed = 1, args = list(cmi = list(lag = 1)))
# bm
# plot(bm)

## ----benchmark-run, echo = FALSE, fig.height = 4, fig.cap = "benchmark_methods(): accuracy per scenario on linear VAR data."----
bm <- .pre("benchmark", benchmark_methods(methods = c("granger", "cmi", "te"), scenarios = c("x_to_y", "bidirectional", "independent"),
                        simulator = sim_var, n = 300, reps = 10, seed = 1, args = list(cmi = list(lag = 1))))
bm$simulator <- "sim_var"
bm
plot(bm)

## ----benchmark2, eval = FALSE-------------------------------------------------------------------------------
# bm2 <- benchmark_methods(methods = c("granger", "cmi", "te"), scenarios = c("x_to_y", "independent"),
#                          simulator = sim_nonlinear, n = 300, reps = 10, seed = 1, args = list(cmi = list(lag = 1)))
# plot(bm2)

## ----benchmark2-run, echo = FALSE, fig.height = 4, fig.cap = "Accuracy per scenario on stochastic series with a nonlinear link."----
bm2 <- .pre("benchmark2", benchmark_methods(methods = c("granger", "cmi", "te"), scenarios = c("x_to_y", "independent"),
                         simulator = sim_nonlinear, n = 300, reps = 10, seed = 1, args = list(cmi = list(lag = 1))))
bm2$simulator <- "sim_nonlinear"
plot(bm2)

## ----bayes--------------------------------------------------------------------------------------------------
bc <- bayes_control(prior = "spike_slab", scale = 1, inclusion_prob = 0.5, n_iter = 1000, chains = 2, credible = 0.95)
rb <- rcausality(d, bayes = TRUE, control = bc, seed = 1)
rb
rb$bayes_fits[["x -> y"]]

## ----bayes-priors-------------------------------------------------------------------------------------------
sapply(c("spike_slab", "normal", "g", "hyper_g", "bic"), function(pr)
  rcausality(d, bayes = TRUE, control = bayes_control(prior = pr, n_iter = 200, chains = 1))$pairs$bf10)

## ----bayes2-------------------------------------------------------------------------------------------------
rc <- rcausality(lg, method = "cmi", lag = 1, bayes = TRUE, seed = 1,
                 control = bayes_control(effect_prior = "half_cauchy", scale = 1, null_model = "kde", n_draws = 4000))
rc$bayes
surrogate_bf(0.23, rnorm(200, 0, 0.02))     # the generic test on its own

## ----bayes-plot, fig.height = 4, fig.cap = "plot(rb, 'posterior'): posterior probability of every directed link with its Bayes factor, and the credible interval of Geweke's measure."----
rcausality(sim_logistic_bdc(800, "x_to_y", seed = 1), method = "dc", bayes = TRUE,
           control = bayes_control(case_prior = c(1, 1, 1, 4, 4)))$pairs[, c("cause", "effect", "post_prob", "bf10")]
plot(rb, "posterior")

## ----forecast, fig.height = 7, fig.cap = "predict(): hold-out one-step predictions of the own-lags model (dashed) and the causal model (blue), and the h-step forecasts with 95 % intervals."----
fc <- predict(rn, h = 8)
fc
plot(fc, n_last = 80)

## ----cores, eval = FALSE------------------------------------------------------------------------------------
# rcausality(net, method = "cmi", cores = 2, seed = 1)
# rcausality(net, method = "cmi", cores = "auto", seed = 1)   # all physical cores but one
# options(Rcausality.cores = 2)                               # for every call of the session

## ----cores-check, echo = TRUE-------------------------------------------------------------------------------
r1 <- rcausality(lg, method = "te", seed = 1, cores = 1)
r2 <- rcausality(lg, method = "te", seed = 1, cores = 2)
identical(r1$pairs, r2$pairs)

## ----own, eval = FALSE--------------------------------------------------------------------------------------
# my <- read.csv("series.csv")
# my <- prep_series(my, diff = 1)          # first differences, linear interpolation of NAs
# plot_series(my)
# res <- rcausality(my, method = "cmi", cores = 2, seed = 1)
# res; plot(res, "all")
# compare_methods(my, methods = c("granger", "cmi", "te"), seed = 1)

