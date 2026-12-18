## ----setup, include = FALSE---------------------------------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = FALSE, warning = FALSE,
                      fig.width = 7.5, fig.height = 4.6, fig.align = "center", out.width = "100%",
                      dev = if (requireNamespace("svglite", quietly = TRUE)) "svglite" else
                        if (isTRUE(capabilities("cairo"))) "svg" else "png")
library(Rcausality)
options(width = 110)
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

## ----methods------------------------------------------------------------------------------------------------
causal_methods()[, c("method", "type", "conditional", "pooled", "min_length")]

## ----oneif, eval = FALSE------------------------------------------------------------------------------------
# d <- sim_nonlinear(300, "x_to_y", seed = 1)
# rcausality(d, method = "te", method_args = list(bins = 6))     # a method setting
# rcausality(d, method = "te", bayes = TRUE)                     # the Bayesian variant
# rcausality(d, method = "te", bayes = TRUE, cores = 2)          # in parallel

## ----data---------------------------------------------------------------------------------------------------
pd <- sim_panel(n_units = 30, n_time = 25, scenario = "x_to_y", prevalence = 0.6,
                coupling = 0.5, seed = 1)
head(pd, 3)

## ----panel--------------------------------------------------------------------------------------------------
pg <- rcausality(pd, id = "unit", time = "time", seed = 1)
pg

## ----heat, fig.height = 2.9, fig.cap = "Heat map of a panel analysis. Rows: links; columns: units and the two panel-level tests. A coloured cell is a link in that unit (the colour shows the strength of the evidence, or the lag when the lags differ), a star marks the cells that remain after the false-discovery-rate correction."----
plot(pg)

## ----units, fig.height = 3.3, fig.cap = "The evidence of every unit for the two links, sorted. A panel-level link can be carried by many units or by a few."----
plot(pg, "units")

## ----size, echo = FALSE-------------------------------------------------------------------------------------
size_tab <- .pre("panel-size", {
  ns <- asNamespace("Rcausality")
  one <- function(s, N, T, sc, ar) {
    p <- sim_panel(n_units = N, n_time = T, scenario = sc, ar = ar, seed = s)
    a <- rcausality(p, id = "unit", time = "time", lag = 1, seed = s, adjust = "none")
    P <- a$panel[a$panel$cause == "y", ]                          # y -> x: no such link in any scenario
    dh <- rcausality(p, id = "unit", time = "time", lag = 1, seed = s, adjust = "none",
                     panel = panel_control(levels = c("units", "group"), combine = "dh"))$panel
    U <- ns$.panel_units(p, "unit", "time")$units
    fe <- ns$.pooled_F(ns$.panel_design(U, "x", "y", character(0), 1L))$p_value
    c(dh = dh$p_freq[dh$cause == "y"] < 0.05, fe = fe < 0.05, group = P$p_freq[P$level == "group"] < 0.05,
      pooled = P$p_freq[P$level == "pooled"] < 0.05, both = a$pairs$p_value[a$pairs$cause == "y"] < 0.05)
  }
  cfg <- list(list("independent series, AR coefficient 0.5", 30, 20, "independent", 0.5),
              list("independent series, AR coefficient 0.8", 30, 20, "independent", 0.8),
              list("reverse direction of a true link, 30 units", 30, 20, "x_to_y", 0.5),
              list("reverse direction of a true link, 100 units", 100, 20, "x_to_y", 0.5))
  do.call(rbind, lapply(cfg, function(g) {
    r <- rowMeans(vapply(seq_len(200), function(s) one(s, g[[2]], g[[3]], g[[4]], g[[5]]), numeric(5)))
    data.frame(panel = g[[1]], units = g[[2]], periods = g[[3]], t(100 * r), check.names = FALSE)
  }))
})
knitr::kable(size_tab, digits = 1, row.names = FALSE,
             col.names = c("Panel (the null hypothesis is true)", "Units", "Periods", "Dumitrescu-Hurlin, asymptotic",
                           "Fixed-effects F test", "Group", "Pooled", "Group or pooled"),
             caption = "Rejection rates (%) of tests at the 5% level when the null hypothesis is true; 200 simulated panels per row, lag order 1.")

## ----nonlinear----------------------------------------------------------------------------------------------
pn <- sim_panel(n_units = 40, n_time = 20, scenario = "x_to_y", nonlinear = TRUE,
                coupling = 0.5, heterogeneity = 0.2, seed = 1)
cmp <- .pre("panel-compare",
            compare_methods(pn, methods = c("granger", "cmi", "rf_granger"),
                            id = "unit", time = "time", n_perm = 200, seed = 1, cores = 2))
cmp
sapply(cmp$results, function(r) r$pairs$p_adj[r$pairs$cause == "x"])   # adjusted p values of x -> y

## ----bayes--------------------------------------------------------------------------------------------------
pb <- rcausality(pd, id = "unit", time = "time", bayes = TRUE, prior = "hyper_g", seed = 1)
pb

## ----drivers------------------------------------------------------------------------------------------------
d <- sim_drivers(300, seed = 1)
cd <- causal_drivers(d, target = "y")
cd

## ----ladder, fig.height = 4.8, fig.cap = "The lag ladder. The target stands on the right; every driver is placed in the column of its lag, from top to bottom by importance. Solid arrows are direct links, dashed arrows links that vanish given the other series; the bar in a box is the importance; the thin arrows are the links among the explanatory variables."----
plot(cd)

## ----importance, fig.height = 3, fig.cap = "Importance of the explanatory variables with their evidence, lag and role."----
plot(cd, "importance")

## ----drivers-cmi--------------------------------------------------------------------------------------------
ct <- .pre("drivers-cmi",
           causal_drivers(d, target = "y", method = "cmi", bayes = TRUE, max_lag = 3,
                          n_perm = 200, seed = 1, cores = 2))
ct$drivers[, c("driver", "lag", "bf10", "significant", "importance", "direct", "role")]

## ----pdrivers-----------------------------------------------------------------------------------------------
pdd <- sim_panel(n_units = 30, n_time = 30, scenario = "drivers", coupling = 0.5, seed = 1)
cp <- .pre("panel-drivers",
           causal_drivers(pdd, target = "y", id = "unit", time = "time", seed = 1))
cp

## ----pheat, fig.height = 3.2, fig.cap = "The drivers of the target in every unit and in the panel."---------
plot(cp, "heatmap")

## ----robust-------------------------------------------------------------------------------------------------
pl <- .pre("panel-placebo", placebo_test(pg, n_placebo = 49, seed = 1, cores = 2))
pl
rb <- .pre("panel-robust",
           robustness(pg, lags = 1:2, n_sub = 10, methods = "toda_yamamoto", seed = 1, cores = 2))
rb

## ----forecast, fig.height = 4.4, fig.cap = "Left: hold-out improvement of the causal model over the own-lags model by unit. Other panels: observed series, one-step hold-out predictions and forecasts for three units."----
fc <- predict(pg, h = 4)
fc
plot(fc, units = c("u01", "u02", "u03"))

## ----fcmp---------------------------------------------------------------------------------------------------
.pre("panel-fcmp",
     forecast_compare(pd, methods = c("granger", "toda_yamamoto"), id = "unit", time = "time", seed = 1))

## ----cores, eval = FALSE------------------------------------------------------------------------------------
# options(Rcausality.cores = 2)                         # for the session
# rcausality(pd, id = "unit", time = "time", method = "cmi", cores = 2, seed = 1)

