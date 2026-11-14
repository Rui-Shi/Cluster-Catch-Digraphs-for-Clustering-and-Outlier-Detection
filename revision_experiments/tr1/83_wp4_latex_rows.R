#!/usr/bin/env Rscript
# 83_wp4_latex_rows.R -- print the LaTeX table rows for the WP4 write-up.
#
# Every number that goes into the manuscript or the supplement for WP4 is
# emitted here and pasted, so that no value is typed by hand. The inputs are
# the tables tr1/82_wp4_metrics.R builds, taken from 82 itself: 82 is sourced
# into its own environment, as tr1/92_wp3_stats.R sources it, so the eight
# competitors are 82's own doubles (`main`) and the nine incumbent methods are
# 82's `fx`, the exact values of the published runs (82's `ex9`) rounded half
# up. Sourcing 82 runs its gate and re-writes its three outputs, which are
# deterministic; this script writes nothing itself.
#
# Rounding is 82's, never repeated here: every per-data-set value is the exact
# value rounded half up at the third decimal (82's h3()), every aggregate is
# the exact mean or median of those 3-decimal values rounded half up (82's
# hmean(), hmedian()), and the threshold-free native aggregates are 82's
# nat_agg (the unrounded per-data-set values averaged, then rounded half up).
# f3() below only formats a value that is already at three decimals, and
# stops on any other. The seed standard deviations keep sprintf("%.4f").

suppressMessages(library(here))
options(width = 250)

TR1 <- here::here("revision_experiments/tr1")
E82 <- new.env()
invisible(capture.output(source(file.path(TR1, "82_wp4_metrics.R"), local = E82)))
cat("%% 82_wp4_metrics.R sourced (its gate on tab:Real_Data_Aggregate passed)\n")

h3 <- E82$h3; hmean <- E82$hmean; hmedian <- E82$hmedian
ORDER <- E82$ORDER
PROPOSED <- E82$PROPOSED
NEWM <- c("ECOD", "COPOD", "DIF", "LUNAR", "GLOSH", "OPTICS", "MutualKNN", "SNN")
INCUMBENT <- c(PROPOSED, "LOF", "DBSCAN", "MST", "ODIN", "iForest")
# block 1 = takes no contamination fraction as input; block 2 = is given one
BLOCK1 <- c(PROPOSED, "LOF", "iForest", "MST", "ODIN")

f3 <- function(x) {   # format only: x must already be at three decimals
  stopifnot(is.numeric(x), all(x == E82$i3(x) / 1000))
  sprintf("%.3f", x)
}

# --- the eight new methods: 82's own doubles (all regimes, seeds, k rules) ---
main <- E82$main

# --- the nine incumbent methods: 82's fx, exact values rounded half up ------
fx <- E82$fx
stopifnot(nrow(fx) == 16 * 9)
inc <- function(ds, m, col) {
  v <- fx[[col]][fx$dataset == ds & fx$method == m]
  stopifnot(length(v) == 1); v
}

# --- the eight new methods, rounded half up ----------------------------------
wp4v <- function(ds, m, col, regime = "T1") {
  v <- main[[col]][main$dataset == ds & main$method == m & main$regime == regime]
  stopifnot(length(v) == 1); h3(v)
}

# combined per-cell F2/BA table over all 17 methods, T1
cell <- do.call(rbind, lapply(ORDER, function(ds) {
  do.call(rbind, lapply(c(INCUMBENT, NEWM), function(m) data.frame(
    dataset = ds, method = m,
    F2 = if (m %in% INCUMBENT) inc(ds, m, "F2") else wp4v(ds, m, "F2"),
    BA = if (m %in% INCUMBENT) inc(ds, m, "BA") else wp4v(ds, m, "BA"),
    stringsAsFactors = FALSE)))
}))

hdr <- function(s) cat("\n%% ---------- ", s, " ----------\n", sep = "")

# ===========================================================================
# 1. main text: tab:Real_Data_Aggregate, two blocks
# ===========================================================================
aggr <- function(ms) {
  a <- do.call(rbind, lapply(ms, function(m) {
    g <- cell[cell$method == m, ]
    data.frame(method = m, mean_F2 = hmean(g$F2), median_F2 = hmedian(g$F2),
               mean_BA = hmean(g$BA), median_BA = hmedian(g$BA),
               stringsAsFactors = FALSE)
  }))
  a[order(-a$mean_F2), ]
}
BLOCK2 <- setdiff(c(INCUMBENT, NEWM), BLOCK1)
a1 <- aggr(BLOCK1); a2 <- aggr(BLOCK2); a17 <- aggr(c(INCUMBENT, NEWM))

hdr("main text tab:Real_Data_Aggregate -- BLOCK 1 (no contamination input)")
for (i in seq_len(nrow(a1))) {
  b <- a1$method[i] == "SUN-MCCD"
  w <- function(x) if (b) sprintf("\\textbf{%s}", f3(x)) else f3(x)
  nm <- if (b) "\\textbf{SUN-MCCD}" else a1$method[i]
  cat(sprintf("  %-18s & %s & %s & %s & %s \\\\ \\hline\n", nm,
              w(a1$mean_F2[i]), w(a1$median_F2[i]), w(a1$mean_BA[i]), w(a1$median_BA[i])))
}
hdr("main text tab:Real_Data_Aggregate -- BLOCK 2 (given a contamination fraction)")
for (i in seq_len(nrow(a2)))
  cat(sprintf("  %-18s & %s & %s & %s & %s \\\\ \\hline\n", a2$method[i],
              f3(a2$mean_F2[i]), f3(a2$median_F2[i]), f3(a2$mean_BA[i]), f3(a2$median_BA[i])))

cat("\n%% block-1 check: is SUN-MCCD first on all four?\n")
for (col in c("mean_F2", "median_F2", "mean_BA", "median_BA")) {
  v <- a1[[col]]; names(v) <- a1$method
  cat(sprintf("%%   %-10s SUN-MCCD %.3f, best other %.3f (%s) -> %s\n", col,
              v[["SUN-MCCD"]], max(v[names(v) != "SUN-MCCD"]),
              paste(names(v)[names(v) != "SUN-MCCD" &
                             v == max(v[names(v) != "SUN-MCCD"])], collapse = "/"),
              ifelse(v[["SUN-MCCD"]] == max(v), "FIRST", "NOT FIRST")))
}
cat("%% overall rank of SUN-MCCD among the 17:\n")
for (col in c("mean_F2", "median_F2", "mean_BA", "median_BA")) {
  v <- a17[[col]]; names(v) <- a17$method
  bo <- max(v[names(v) != "SUN-MCCD"])
  cat(sprintf("%%   %-10s rank %2d of 17 | %.3f vs %.3f (%s) | %+0.3f\n", col,
              sum(v > v[["SUN-MCCD"]]) + 1, v[["SUN-MCCD"]], bo,
              paste(names(v)[names(v) != "SUN-MCCD" & v == bo], collapse = "/"),
              v[["SUN-MCCD"]] - bo))
}

# ===========================================================================
# 2. main text: tab:Real_Data_Result_Summary, rebuilt over 17 methods
# ===========================================================================
hdr("main text tab:Real_Data_Result_Summary (17 methods, T1)")
for (ds in ORDER) {
  g <- cell[cell$dataset == ds, ]
  f <- g$F2; names(f) <- g$method
  bo <- names(f)[f == max(f)]
  p <- f[names(f) %in% PROPOSED]; bp <- names(p)[p == max(p)]
  cat(sprintf("  %-12s & %-12s & %s & %-8s & %s & %d \\\\ \\hline\n", ds,
              paste(bo, collapse = "/"), f3(max(f)),
              paste(bp, collapse = "/"), f3(max(p)),
              sum(f > f[["SUN-MCCD"]]) + 1))
}
prop_win <- sum(sapply(ORDER, function(ds) {
  g <- cell[cell$dataset == ds, ]; any(g$method[g$F2 == max(g$F2)] %in% PROPOSED) }))
sun_sole <- sum(sapply(ORDER, function(ds) {
  g <- cell[cell$dataset == ds, ]; w <- g$method[g$F2 == max(g$F2)]
  length(w) == 1 && w == "SUN-MCCD" }))
bp_sun <- sum(sapply(ORDER, function(ds) {
  g <- cell[cell$dataset == ds & cell$method %in% PROPOSED, ]
  "SUN-MCCD" %in% g$method[g$F2 == max(g$F2)] }))
cat(sprintf("%%   a proposed method attains the highest F2 on %d of 16\n", prop_win))
cat(sprintf("%%   SUN-MCCD is the sole best overall on %d of 16\n", sun_sole))
cat(sprintf("%%   SUN-MCCD is the best proposed method on %d of 16\n", bp_sun))
lowd <- ORDER[c(3,4,5,6,7,9,10,14,15,16)]   # d <= 10
hid  <- setdiff(ORDER, lowd)                 # d >= 12
for (nmn in names(list(lowd = lowd, hid = hid))) {
  s <- list(lowd = lowd, hid = hid)[[nmn]]
  n <- sum(sapply(s, function(ds) { g <- cell[cell$dataset == ds, ]
    any(g$method[g$F2 == max(g$F2)] %in% PROPOSED) }))
  cat(sprintf("%%   proposed best on %d of %d data sets (%s)\n", n, length(s), nmn))
}

# ===========================================================================
# 3. main-text prose numbers: the best competitor on named data sets
# ===========================================================================
hdr("prose: best non-proposed method per data set (T1)")
for (ds in ORDER) {
  g <- cell[cell$dataset == ds & !(cell$method %in% PROPOSED), ]
  b <- g[g$F2 == max(g$F2), ]
  cat(sprintf("%%   %-12s best competitor %-14s F2 %s | SUN-MCCD %s | best proposed %s\n",
              ds, paste(b$method, collapse = "/"), f3(max(g$F2)),
              f3(cell$F2[cell$dataset == ds & cell$method == "SUN-MCCD"]),
              f3(max(cell$F2[cell$dataset == ds & cell$method %in% PROPOSED]))))
}

# ===========================================================================
# 4. supplement: undivided 17-method aggregate, T1
# ===========================================================================
hdr("supplement: undivided 17-method aggregate, T1, ordered by mean F2")
for (i in seq_len(nrow(a17)))
  cat(sprintf("  %-10s & %s & %s & %s & %s \\\\ \\hline\n", a17$method[i],
              f3(a17$mean_F2[i]), f3(a17$median_F2[i]), f3(a17$mean_BA[i]), f3(a17$median_BA[i])))

# ===========================================================================
# 5. supplement: T2 oracle sensitivity aggregate
# ===========================================================================
cell2 <- do.call(rbind, lapply(ORDER, function(ds) {
  do.call(rbind, lapply(c(INCUMBENT, NEWM), function(m) data.frame(
    dataset = ds, method = m,
    F2 = if (m %in% INCUMBENT) inc(ds, m, "F2") else wp4v(ds, m, "F2", "T2"),
    BA = if (m %in% INCUMBENT) inc(ds, m, "BA") else wp4v(ds, m, "BA", "T2"),
    stringsAsFactors = FALSE)))
}))
a17b <- do.call(rbind, lapply(c(INCUMBENT, NEWM), function(m) {
  g <- cell2[cell2$method == m, ]
  data.frame(method = m, mean_F2 = hmean(g$F2), median_F2 = hmedian(g$F2),
             mean_BA = hmean(g$BA), median_BA = hmedian(g$BA),
             stringsAsFactors = FALSE) }))
a17b <- a17b[order(-a17b$mean_F2), ]
hdr("supplement: T2 oracle-regime aggregate (competitors re-thresholded, incumbents NOT)")
for (i in seq_len(nrow(a17b))) {
  star <- if (a17b$method[i] %in% NEWM) "$^{*}$" else ""
  cat(sprintf("  %-10s%-6s & %s & %s & %s & %s \\\\ \\hline\n", a17b$method[i], star,
              f3(a17b$mean_F2[i]), f3(a17b$median_F2[i]), f3(a17b$mean_BA[i]), f3(a17b$median_BA[i])))
}

# ===========================================================================
# 6. supplement: per-cell TPR/TNR and BA/F2 for the eight new methods
# ===========================================================================
hdr("supplement: TPR and TNR, eight new methods, T1")
for (ds in ORDER) {
  v <- unlist(lapply(NEWM, function(m) c(f3(wp4v(ds, m, "TPR")), f3(wp4v(ds, m, "TNR")))))
  cat(sprintf("  %-12s & %s \\\\ \\hline\n", ds, paste(v, collapse = " & ")))
}
hdr("supplement: BA and F2, eight new methods, T1")
for (ds in ORDER) {
  v <- unlist(lapply(NEWM, function(m) c(f3(wp4v(ds, m, "BA")), f3(wp4v(ds, m, "F2")))))
  cat(sprintf("  %-12s & %s \\\\ \\hline\n", ds, paste(v, collapse = " & ")))
}

# ===========================================================================
# 7. supplement: mutual-kNN comparison
# ===========================================================================
hdr("supplement: oracle-k mutual-kNN vs SUN-MCCD and UN-MCCD, T1")
mk   <- main[main$method == "MutualKNN"     & main$regime == "T1", ]
mk10 <- main[main$method == "MutualKNN-k10" & main$regime == "T1", ]
mk0  <- main[main$method == "MutualKNN-m0", ]
mkt <- do.call(rbind, lapply(ORDER, function(ds) data.frame(
  dataset = ds, kstar = mk$k[mk$dataset == ds],
  mF2 = h3(mk$F2[mk$dataset == ds]),   mBA = h3(mk$BA[mk$dataset == ds]),
  k10 = h3(mk10$F2[mk10$dataset == ds]), m0 = h3(mk0$F2[mk0$dataset == ds]),
  sF2 = inc(ds, "SUN-MCCD", "F2"), sBA = inc(ds, "SUN-MCCD", "BA"),
  uF2 = inc(ds, "UN-MCCD",  "F2"), uBA = inc(ds, "UN-MCCD",  "BA"),
  stringsAsFactors = FALSE)))
for (i in seq_len(nrow(mkt)))
  cat(sprintf("  %-12s & %2d & %s & %s & %s & %s & %s & %s & %s & %s \\\\ \\hline\n",
      mkt$dataset[i], mkt$kstar[i], f3(mkt$mF2[i]), f3(mkt$mBA[i]), f3(mkt$k10[i]),
      f3(mkt$m0[i]), f3(mkt$sF2[i]), f3(mkt$sBA[i]), f3(mkt$uF2[i]), f3(mkt$uBA[i])))
cat(sprintf("%%   SUN-MCCD F2 ahead on %d of 16, BA ahead on %d of 16\n",
            sum(mkt$sF2 > mkt$mF2), sum(mkt$sBA > mkt$mBA)))
cat(sprintf("%%   UN-MCCD F2 ahead on %d of 16; mutual-kNN ahead on %d; tied %d\n",
            sum(mkt$uF2 > mkt$mF2), sum(mkt$mF2 > mkt$uF2), sum(mkt$uF2 == mkt$mF2)))
cat(sprintf("%%   mean F2: oracle-k %.3f, k=10 %.3f, m_i=0 %.3f, SUN %.3f, UN %.3f\n",
            hmean(mkt$mF2), hmean(mkt$k10), hmean(mkt$m0),
            hmean(mkt$sF2), hmean(mkt$uF2)))
cat(sprintf("%%   mean BA: oracle-k %.3f, SUN %.3f, UN %.3f\n",
            hmean(mkt$mBA), hmean(mkt$sBA), hmean(mkt$uBA)))
sn   <- main[main$method == "SNN"     & main$regime == "T1", ]
sn10 <- main[main$method == "SNN-k10" & main$regime == "T1", ]
cat(sprintf("%%   SNN mean F2: oracle-k %.3f, fixed k=10 %.3f\n",
            hmean(h3(sn$F2[match(ORDER, sn$dataset)])),
            hmean(h3(sn10$F2[match(ORDER, sn10$dataset)]))))   # 82 rounds per cell first

# ===========================================================================
# 8. supplement: threshold-free native variants
# ===========================================================================
hdr("supplement: threshold-free native variants (no contamination argument)")
nat <- E82$nat_agg   # unrounded per-data-set values averaged, then rounded half up
stopifnot(setequal(nat$method, c("HDBSCAN-noise", "OPTICS-noise", "MutualKNN-m0")))
nat <- nat[order(-nat$mean_F2), ]
for (i in seq_len(nrow(nat)))
  cat(sprintf("  %-16s & %s & %s & %s & %s \\\\ \\hline\n", nat$method[i],
              f3(nat$mean_F2[i]), f3(nat$median_F2[i]), f3(nat$mean_BA[i]), f3(nat$median_BA[i])))

# ===========================================================================
# 9. supplement: DIF and LUNAR seed stability
# ===========================================================================
hdr("supplement: DIF and LUNAR, mean and s.d. over five seeds, T1")
sd4 <- function(x) sprintf("%.4f", x)
for (ds in ORDER) {
  d <- main[main$dataset == ds & main$method == "DIF"   & main$regime == "T1", ]
  l <- main[main$dataset == ds & main$method == "LUNAR" & main$regime == "T1", ]
  cat(sprintf("  %-12s & %s & %s & %s & %s & %s & %s & %s & %s \\\\ \\hline\n", ds,
      f3(h3(d$F2)), sd4(d$sd_F2), f3(h3(d$BA)), sd4(d$sd_BA),
      f3(h3(l$F2)), sd4(l$sd_F2), f3(h3(l$BA)), sd4(l$sd_BA)))
}
for (m in c("DIF", "LUNAR")) {
  h <- main[main$method == m & main$regime == "T1", ]
  cat(sprintf("%%   %-5s sd(F2) %.4f--%.4f mean %.4f (max on %s); sd(BA) %.4f--%.4f mean %.4f\n",
      m, min(h$sd_F2), max(h$sd_F2), mean(h$sd_F2), h$dataset[which.max(h$sd_F2)],
      min(h$sd_BA), max(h$sd_BA), mean(h$sd_BA)))
}

# ===========================================================================
# 10. R1.3: HDBSCAN/GLOSH against the shape-adaptive pair
# ===========================================================================
hdr("R1.3 counts: GLOSH vs SU-MCCD and SUN-MCCD, T1")
gl <- sapply(ORDER, function(ds) wp4v(ds, "GLOSH", "F2"))
su <- sapply(ORDER, function(ds) inc(ds, "SU-MCCD",  "F2"))
sn2 <- sapply(ORDER, function(ds) inc(ds, "SUN-MCCD", "F2"))
cat(sprintf("%%   SU-MCCD F2 ahead of GLOSH on %d of 16; GLOSH ahead on %d; tied %d\n",
            sum(su > gl), sum(gl > su), sum(su == gl)))
cat(sprintf("%%   SUN-MCCD F2 ahead of GLOSH on %d of 16; GLOSH ahead on %d; tied %d\n",
            sum(sn2 > gl), sum(gl > sn2), sum(sn2 == gl)))
cat(sprintf("%%   mean F2: GLOSH %.3f, OPTICS %.3f, SU-MCCD %.3f, SUN-MCCD %.3f\n",
            hmean(gl), hmean(sapply(ORDER, function(ds) wp4v(ds, "OPTICS", "F2"))),
            hmean(su), hmean(sn2)))

# ===========================================================================
# 2026-09-26: label-free k for mutual-kNN and SNN (round(sqrt(n)), ODIN's rule)
# is the primary result above; the label-chosen k is printed here as an upper
# bound, unranked, for the main-text aggregate table and the supplement k table.
# ===========================================================================
hdr("main text tab:Real_Data_Aggregate -- upper-bound rows (k chosen with the true labels; not ranked)")
for (m in c("MutualKNN-oracle", "SNN-oracle")) {
  g <- main[main$method == m & main$regime == "T1", ]; g <- g[match(ORDER, g$dataset), ]
  f2 <- sapply(ORDER, function(ds) wp4v(ds, m, "F2")); ba <- sapply(ORDER, function(ds) wp4v(ds, m, "BA"))
  cat(sprintf("  %-18s & %s & %s & %s & %s \\\\ \\hline\n", m,
              f3(hmean(f2)), f3(hmedian(f2)), f3(hmean(ba)), f3(hmedian(ba))))
}
hdr("supplement: mutual-kNN at k = round(sqrt(n)) and at the label-chosen k, vs SUN-MCCD and UN-MCCD, T1")
for (ds in ORDER) {
  kq <- main$k[main$dataset == ds & main$method == "MutualKNN" & main$regime == "T1"]
  ko <- main$k[main$dataset == ds & main$method == "MutualKNN-oracle" & main$regime == "T1"]
  cat(sprintf("  %-12s & %2d & %s & %s & %2d & %s & %s & %s & %s & %s & %s \\\\ \\hline\n", ds,
              kq, f3(wp4v(ds, "MutualKNN", "F2")), f3(wp4v(ds, "MutualKNN", "BA")),
              ko, f3(wp4v(ds, "MutualKNN-oracle", "F2")), f3(wp4v(ds, "MutualKNN-oracle", "BA")),
              f3(inc(ds, "SUN-MCCD", "F2")), f3(inc(ds, "SUN-MCCD", "BA")),
              f3(inc(ds, "UN-MCCD", "F2")), f3(inc(ds, "UN-MCCD", "BA"))))
}
cnt <- function(a, b) sprintf("%d ahead, %d behind, %d tied", sum(a > b), sum(b > a), sum(a == b))
for (m in c("MutualKNN", "MutualKNN-oracle")) for (p in c("SUN-MCCD", "UN-MCCD")) for (col in c("F2", "BA")) {
  a <- sapply(ORDER, function(ds) inc(ds, p, col)); b <- sapply(ORDER, function(ds) wp4v(ds, m, col))
  cat(sprintf("%%   %-8s vs %-16s on %s: %s\n", p, m, col, cnt(a, b)))
}
for (m in c("MutualKNN", "MutualKNN-oracle", "MutualKNN-k10", "SNN", "SNN-oracle", "SNN-k10")) {
  f2 <- sapply(ORDER, function(ds) wp4v(ds, m, "F2")); ba <- sapply(ORDER, function(ds) wp4v(ds, m, "BA"))
  cat(sprintf("%%   %-17s mean F2 %s  mean BA %s\n", m, f3(hmean(f2)), f3(hmean(ba))))
}
hdr("supplement: mutual-kNN m_i = 0 (native), sqrt rule and label-chosen k")
for (m in c("MutualKNN-m0", "MutualKNN-m0-oracle")) {
  g <- main[main$method == m & main$regime == "native", ]
  cat(sprintf("  %-20s & %s & %s & %s & %s \\\\ \\hline\n", m, f3(hmean(h3(g$F2))), f3(hmedian(h3(g$F2))),
              f3(hmean(h3(g$BA))), f3(hmedian(h3(g$BA)))))
}
