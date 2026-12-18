## ----setup, include = FALSE---------------------------------------------------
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
has_ranger <- requireNamespace("ranger", quietly = TRUE)
# (Python is not started during R CMD check)
has_tigramite <- !nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")) && pcmci_available()

## ----granger------------------------------------------------------------------
d <- sim_var(400, "x_to_y", seed = 1)
bf <- sapply(c("spike_slab", "normal", "bic", "g", "hyper_g"), function(pr)
  rcausality(d, bayes = TRUE, control = bayes_control(prior = pr, n_iter = 200, chains = 1))$pairs$bf10)
rownames(bf) <- c("y -> x", "x -> y"); signif(bf, 3)

## ----granger-lags, fig.height = 4, fig.cap = "The lag scan of the Granger statistic on the VAR(1) pair: the evidence for x -> y is strongest at lag 1 and decays, y -> x stays at the noise level."----
plot(rcausality(d), "lags")

## ----zlatniczki---------------------------------------------------------------
set.seed(5); n <- 400
e1 <- rnorm(n); e2 <- 0.8 * e1 + 0.6 * rnorm(n)        # correlated innovations: a common shock within the period
common <- data.frame(x = as.numeric(stats::filter(e1, 0.5, "recursive")),
                     y = as.numeric(stats::filter(e2, 0.5, "recursive")))
r_dir <- rcausality(sim_var(n, "x_to_y", seed = 1), method = "cmi_lag", lag = 1, seed = 1)
r_com <- rcausality(common, method = "cmi_lag", lag = 1, seed = 1)
rbind(direct = c(class = r_dir$classes$class, instant_p = signif(r_dir$instant$p_value, 2)),
      common = c(class = r_com$classes$class, instant_p = signif(r_com$instant$p_value, 2)))

## ----zlatniczki-conv, fig.height = 3.8, fig.cap = "Convergence of the contemporaneous CMI in the history depth (Zlatniczki et al. 2021, Appendix A)."----
dd <- sim_var(n, "x_to_y", seed = 1)
cv <- cbind(common_driver = cmi_convergence(common$x, common$y, lag = 0, depths = 1:4)$cmi,
            direct_link   = cmi_convergence(dd$x, dd$y, lag = 0, depths = 1:4)$cmi)
matplot(1:4, cv, type = "b", pch = 16, lwd = 2, lty = 1, col = c("#B2403A", "#2B5C8A"), xlab = "history depth d",
        ylab = "I(x[t]; y[t] | pasts of depth d)", xaxt = "n", main = "Contemporaneous CMI vs history depth", font.main = 2)
axis(1, 1:4); abline(h = 0, lty = 3, col = "grey50")
legend("topright", c("common shock", "direct link x -> y"), col = c("#B2403A", "#2B5C8A"), lwd = 2, pch = 16, bty = "n")

## ----markov-------------------------------------------------------------------
w <- sim_turnwheel(5000, seed = 1); N <- nrow(w)
mp <- function(x) markov_test(x, m = 1, n_perm = 49, seed = 1)$p_value
pv <- c(alice = mp(w$alice), bob = mp(w$bob), barry = mp(w$barry),
        `alice[t] x bob[t+1]` = mp(cbind(w$alice[-N], w$bob[-1])), `bob x barry` = mp(cbind(w$bob, w$barry)))
round(pv, 3)

## ----markov-plot, fig.height = 3.8, fig.cap = "Markov-property p values of the turn-wheel series (Stippinger et al. 2023, Fig. 2): the driver and the lagged driver-driven joint are Markov, the driven series and the joint of the two driven series are not."----
bp <- barplot(pv, col = ifelse(pv < 0.05, "#B2403A", "#1B7A43"), ylim = c(0, 1), ylab = "p value of the Markov test",
              names.arg = rep("", 5), border = "grey40", main = "Turn-wheel: who is Markov?", font.main = 2)
mtext(names(pv), side = 1, at = bp, line = 1, cex = 0.75); abline(h = 0.05, lty = 3, col = "grey40")
legend("topleft", c("Markov (p >= 0.05)", "not Markov"), fill = c("#1B7A43", "#B2403A"), bty = "n", cex = 0.8)

## ----markov-rc----------------------------------------------------------------
rcausality(w[1:800, c("alice", "bob")], method = "markov", memory = 1, n_perm = 49, n_markov = 49, seed = 1)$classes$relation

## ----df, fig.height = 4.4, fig.cap = "sigma(sigma_W, N) profile of the z subsystem (Telcs et al. 2025, Figs. 1-2): the N = 0 line is flat, every N >= 1 line is proportional to the width, so one constraint determines z."----
d <- sim_df_rotation(800, "deterministic", seed = 1)
dz <- df_variance(d[, c("z1", "z2")], max_constr = 3, n_perm = 29, seed = 1)
dz
plot(dz)

## ----df2, eval = FALSE--------------------------------------------------------
# d <- sim_df_rotation(1500, "deterministic", seed = 1)
# r <- rcausality(d[, c("z1", "x1")], method = "df", lag = 1, max_constr = 4, n_perm = 39, seed = 1)
# r$df[, c("df_x", "df_y", "df_joint", "table2", "decided_by")]
# r$classes$relation

## ----df2-run, echo = FALSE----------------------------------------------------
d <- sim_df_rotation(1500, "deterministic", seed = 1)
r <- .pre("df2", rcausality(d[, c("z1", "x1")], method = "df", lag = 1, max_constr = 4, n_perm = 39, seed = 1))
r$df[, c("df_x", "df_y", "df_joint", "table2", "decided_by")]
r$classes$relation

## ----dc, fig.height = 4.2, fig.cap = "Dimensional causality on the hidden-common-cause pattern (Benko et al. 2024, Fig. 1): D_X = D_Y < D_J < D_Z and the posterior concentrates on the common cause."----
db <- sim_logistic_bdc(2000, "common_cause", seed = 1)
dc <- dimensional_causality(db$x, db$y, m = 4, k_range = seq(12, 36, by = 8), seed = 1)
dc
plot(dc)

## ----dc-all-------------------------------------------------------------------
sapply(c("x_to_y", "bidirectional", "common_cause", "independent"), function(sc) {
  dd <- sim_logistic_bdc(1500, sc, seed = 2)
  dimensional_causality(dd$x, dd$y, m = 4, k_range = seq(12, 36, by = 8), seed = 1)$best
})

## ----ccdh, fig.height = 4.4, fig.cap = "CCDH compression curves (Stippinger et al., Fig. 1a): the joint of the driven x1 with the driver x0 is as compressible as x1 alone, the other joint is not."----
d3 <- sim_logistic3(1000, "driver", b = 0.4, seed = 3)        # x0 drives x1 and x2
cc <- ccdh(d3$x0, d3$x1, m = 3, n_surr = 30, seed = 1)
cc
plot(cc)

## ----ccdh2--------------------------------------------------------------------
ccdh(d3$x1, d3$x2, m = 3, n_surr = 30, seed = 1)$verdict        # both driven by the hidden x0
dm <- sim_logistic3(1000, "mutual", c = 0.4, seed = 3)
ccdh(dm$x1, dm$x2, m = 3, n_surr = 30, seed = 1)$verdict        # mutual coupling

## ----dfe, eval = has_ranger, fig.height = 4.2, fig.cap = "Conditional-entropy surfaces of a coupled binary pair and the class probabilities of the random forest (Jakovac et al.)."----
m <- dfe_train(n_per_class = 30, lengths = c(500, 1000), seed = 1)
dp <- sim_markov_pair(1500, "x_to_y", seed = 3)
fe <- dfe_classify(dp$x, dp$y, model = m)
fe
plot(fe)

## ----pid, fig.height = 4, fig.cap = "MAR-PID atoms of the mixed example (Telcs 2026, Table 2): redundancy at q = 0 turns into synergy at q = 1."----
set.seed(1); n <- 2000; qs <- c(0, 0.25, 0.5, 0.75, 1)
atoms <- sapply(qs, function(q) {
  V1 <- rbinom(n, 1, 0.5); V2 <- ifelse(runif(n) < q, rbinom(n, 1, 0.5), V1)
  A <- ifelse(runif(n) < q, as.integer(xor(V1, V2)), V1)
  marpid(A, V1, V2, k_target = 1, k_source = 1)$atoms[c("redundant", "unique_1", "unique_2", "synergy")]
})
colnames(atoms) <- paste0("q = ", qs); round(atoms, 2)
barplot(atoms, col = c("#1B7A43", "#2B5C8A", "#7FB3D5", "#B2403A"), border = "grey40", ylab = "bits",
        main = "Information atoms of A about (V1, V2)", font.main = 2, legend.text = rownames(atoms),
        args.legend = list(x = "top", horiz = TRUE, bty = "n", cex = 0.8, inset = -0.02), ylim = c(0, 1.25))

## ----pid-rc-------------------------------------------------------------------
rcausality(sim_var(600, "x_to_y", seed = 1), method = "pid", lag = 1, seed = 1)$pairs[, c("cause", "effect", "statistic", "p_adj", "significant")]

## ----hirata, dev = "png", dpi = 110, fig.height = 3.6, fig.cap = "Recurrence plots of a driver x, a driven y, and the coverage picture: the tight recurrences of y that fall on recurrences of x (green) versus those that do not (red)."----
dh <- sim_logistic_bdc(800, "x_to_y", seed = 1)
h <- hirata_rp(dh$x, dh$y, E = 3, n_surr = 50, seed = 1)
h
plot(h)

## ----krakovska, fig.height = 3.8, fig.cap = "Correlation sums of X, Y and the joint of the driven pair: the slopes (dimensions) of the driven Y and of the joint coincide when x drives y, and the slope of the driver X is smaller."----
kc <- krakovska_cd(dh$x, dh$y, E = 3, n_boot = 10, seed = 1)
kc
ex <- embed_delay(dh$x, 3); ey <- embed_delay(dh$y, 3); ej <- embed_delay(sqrt(29 / 31) * dh$x + dh$y, 3)
cs <- lapply(list(X = ex, Y = ey, joint = ej), corr_dim, n_boot = 0)
plot(NA, xlim = range(sapply(cs, function(z) range(log(z$radii)))), ylim = range(sapply(cs, function(z) range(log(z$corr_sum)))),
     xlab = "log r", ylab = "log C(r)", main = "Correlation sums (Grassberger-Procaccia)", font.main = 2)
cols <- c("#B2403A", "#2B5C8A", "#1B7A43")
for (i in 1:3) { z <- cs[[i]]; lines(log(z$radii), log(z$corr_sum), col = cols[i], lwd = 2); points(log(z$radii), log(z$corr_sum), col = cols[i], pch = 16) }
legend("topleft", sprintf("%s: D2 = %.2f", names(cs), sapply(cs, `[[`, "d2")), col = cols, lwd = 2, pch = 16, bty = "n")

## ----baselines, fig.height = 4, fig.cap = "Convergent cross mapping on coupled logistic maps: the skill of y xmap x (x drives y) converges to a high value; the reverse stays low."----
lg <- sim_logistic(500, "x_to_y", seed = 2)
te <- transfer_entropy(lg$x, lg$y, n_surr = 100, seed = 1); c(TE = te$te, TE_eff = te$te_eff, p = te$p_value)
r1 <- ccm(lg$x, lg$y, E = 3, n_surr = 50, seed = 1); r2 <- ccm(lg$y, lg$x, E = 3, n_surr = 50, seed = 1)
plot(r1$rho$lib_size, r1$rho$rho, type = "b", pch = 16, lwd = 2, col = "#2B5C8A", log = "x", ylim = c(0, 1),
     xlab = "library size", ylab = "cross-map skill rho", main = "CCM: convergence with the library size", font.main = 2)
lines(r2$rho$lib_size, r2$rho$rho, type = "b", pch = 16, lwd = 2, col = "#B2403A")
legend("right", c(sprintf("y xmap x (x -> y): rho = %.2f", r1$rho_max), sprintf("x xmap y (y -> x): rho = %.2f", r2$rho_max)),
       col = c("#2B5C8A", "#B2403A"), lwd = 2, pch = 16, bty = "n", cex = 0.85)

## ----pcmci, eval = has_tigramite----------------------------------------------
# net <- sim_var(500, n_series = 3, seed = 1)
# rp <- pcmci(net, tau_max = 2)
# rp$pairs[, c("cause", "effect", "lag", "statistic", "p_adj", "significant")]

## ----compare1, fig.height = 3.4, fig.cap = "Verdicts on a linear VAR(1) link."----
cv <- compare_methods(sim_var(500, "x_to_y", seed = 1), methods = c("granger", "cmi", "te", "pid"), seed = 1, lag = 1)
cv$table
plot(cv)

## ----compare2, eval = FALSE---------------------------------------------------
# cl <- compare_methods(sim_logistic_bdc(500, "x_to_y", seed = 2), methods = c("granger", "cmi", "te", "ccm", "dc", "hirata", "cd", "ccdh"),
#                       seed = 1, lag = 1, args = list(te = list(method_args = list(reference = "circular"))))
# cl$table
# plot(cl)

## ----compare2-run, echo = FALSE, fig.height = 3.4, fig.cap = "Verdicts on the coupled logistic maps of Benko et al. (x drives y)."----
cl <- .pre("compare2", compare_methods(sim_logistic_bdc(500, "x_to_y", seed = 2), methods = c("granger", "cmi", "te", "ccm", "dc", "hirata", "cd", "ccdh"),
                      seed = 1, lag = 1, args = list(te = list(method_args = list(reference = "circular")))))
cl$table
plot(cl)

## ----bench, eval = FALSE------------------------------------------------------
# bm <- benchmark_methods(methods = c("granger", "te", "ccm", "dc", "ccdh", "hirata", "cd"),
#                         scenarios = c("x_to_y", "bidirectional", "common_cause", "independent"),
#                         simulator = sim_logistic_bdc, n = 500, reps = 5, seed = 1,
#                         args = list(te = list(lag = 1, method_args = list(reference = "circular"))))
# bm
# plot(bm)

## ----bench-run, echo = FALSE, fig.height = 4.6, fig.cap = "Accuracy of the methods on the five coupled-logistic-map patterns (5 replications each, n = 500)."----
bm <- .pre("bench", benchmark_methods(methods = c("granger", "te", "ccm", "dc", "ccdh", "hirata", "cd"),
                        scenarios = c("x_to_y", "bidirectional", "common_cause", "independent"),
                        simulator = sim_logistic_bdc, n = 500, reps = 5, seed = 1,
                        args = list(te = list(lag = 1, method_args = list(reference = "circular")))))
bm$simulator <- "sim_logistic_bdc"
bm
plot(bm)

## ----bench-conf---------------------------------------------------------------
bm$confusion$dc
bm$confusion$granger

## ----bench2, eval = FALSE-----------------------------------------------------
# bv <- benchmark_methods(methods = c("granger", "cmi", "te", "pid"),
#                         scenarios = c("x_to_y", "bidirectional", "independent"), simulator = sim_var,
#                         n = 400, reps = 10, seed = 1, args = list(cmi = list(lag = 1), pid = list(lag = 1)))
# bv
# plot(bv)

## ----bench2-run, echo = FALSE, fig.height = 4.2, fig.cap = "Accuracy on linear VAR pairs."----
bv <- .pre("bench2", benchmark_methods(methods = c("granger", "cmi", "te", "pid"),
                        scenarios = c("x_to_y", "bidirectional", "independent"), simulator = sim_var,
                        n = 400, reps = 10, seed = 1, args = list(cmi = list(lag = 1), pid = list(lag = 1))))
bv$simulator <- "sim_var"
bv
plot(bv)

