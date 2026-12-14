################################################################################
# Microbiology Spectrum revision analyses (Dec 2026)
#  A. Dunn post-hoc for weekly alpha diversity (R1.2: weeks 5-6 dip in Sink A)
#  B. Separating stability components (R1.3): persistence, variability,
#     smoothness (consecutive-sample Bray-Curtis), dispersion
#  C. Stationarity tests (ADF, KPSS) on the Table 1 series (R1.3)
#  D. Gap-aware re-run of ACF / Ljung-Box / ARIMA / LFO-CV (R1.3)
#  E. Weekly top-20 genera + anaerobe-associated genera over time (R1.2, Fig. S3)
# Run from: Home_Sink_Project/Analysis
################################################################################

suppressMessages({
  library(vegan); library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(dunn.test); library(tseries); library(zoo)
  library(forecast); library(mgcv)
})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "revision_analyses_output.txt"), split = TRUE)

COL_A <- "#4575b4"; COL_B <- "#1a9850"

################################################################################
# 0. DATA (same pipeline as alpha_diversity_stability.R)
################################################################################
asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE,
                        stringsAsFactors = FALSE)
metadata  <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt"), stringsAsFactors = FALSE)
meta <- metadata %>% filter(Sink %in% c("Sink A", "Sink B"))

sample_cols <- setdiff(colnames(asv_table), c("OTU ID", "taxonomy"))
asv_mat <- as.matrix(asv_table[, sample_cols]); rownames(asv_mat) <- asv_table$`OTU ID`
shared <- intersect(meta$SampleID, colnames(asv_mat))
meta <- meta %>% filter(SampleID %in% shared)
asv_t <- t(asv_mat[, shared])
keep <- names(which(rowSums(asv_t) >= 14700))
asv_t <- asv_t[keep, ]; meta <- meta %>% filter(SampleID %in% keep)
set.seed(123)
asv_rar <- rrarefy(asv_t, sample = 14700)
asv_rar <- asv_rar[, colSums(asv_rar) > 0]
meta <- meta[match(rownames(asv_rar), meta$SampleID), ]
meta$sink <- sub("Sink ", "", meta$Sink)
cat("Samples:", nrow(asv_rar), "\n"); print(table(meta$sink))

# genus labels
tax <- asv_table$taxonomy; names(tax) <- asv_table$`OTU ID`
genus <- sub(".*g__([^;]*).*", "\\1", tax[colnames(asv_rar)])
genus[!grepl("g__", tax[colnames(asv_rar)]) | genus %in% c("", "NA") |
        grepl("unclassified|uncultured", genus, ignore.case = TRUE)] <- "Unclassified"
genus <- trimws(genus)

################################################################################
# A. ALPHA DIVERSITY: Kruskal-Wallis + Dunn (Bonferroni) by week
################################################################################
cat("\n===== A. Weekly alpha diversity: Kruskal-Wallis + Dunn =====\n")
alpha <- data.frame(SampleID = rownames(asv_rar),
                    Shannon = diversity(asv_rar, "shannon"),
                    Chao1 = estimateR(asv_rar)["S.chao1", ]) %>%
  left_join(meta, by = "SampleID")

dunn_all <- list()
for (s in c("A", "B")) for (m in c("Chao1", "Shannon")) {
  d <- alpha %>% filter(sink == s)
  kw <- kruskal.test(d[[m]] ~ factor(d$Week))
  cat(sprintf("\nSink %s %s: KW chi2=%.2f, p=%.4g\n", s, m, kw$statistic, kw$p.value))
  print(d %>% group_by(Week) %>% summarise(n = n(), median = median(.data[[m]]),
                                           mean = mean(.data[[m]])) %>% as.data.frame())
  dt <- invisible(capture.output(r <- dunn.test(d[[m]], factor(d$Week),
                                                method = "bonferroni", altp = TRUE)))
  res <- data.frame(sink = s, metric = m, comparison = r$comparisons,
                    Z = r$Z, p_unadj = r$altP, p_bonf = r$altP.adjusted)
  dunn_all[[paste(s, m)]] <- res
  sig <- res %>% filter(p_bonf < 0.05)
  cat("Significant pairwise (Bonferroni p<0.05):\n"); print(sig, row.names = FALSE)
  cat("Comparisons involving weeks 5 or 6 (unadjusted p<0.05):\n")
  print(res %>% filter(grepl("\\b(5|6)\\b", comparison), p_unadj < 0.05), row.names = FALSE)
}
write.csv(bind_rows(dunn_all), file.path(out, "dunn_weekly_alpha.csv"), row.names = FALSE)

################################################################################
# B. STABILITY COMPONENTS (Bray-Curtis on rarefied counts)
################################################################################
cat("\n===== B. Stability components =====\n")
bc <- as.matrix(vegdist(asv_rar, "bray"))

comp_rows <- list(); consec_all <- list()
for (s in c("A", "B")) {
  m <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  ids <- m$SampleID
  # persistence: day-1 baseline (as in Table 1) and week-1 reference set
  base1 <- ids[m$Day == min(m$Day)][1]
  wk1 <- ids[m$Week == 1]
  later <- m %>% filter(Week > 1)
  d_day1 <- bc[base1, later$SampleID]
  d_wk1 <- sapply(later$SampleID, function(x) mean(bc[x, wk1]))
  # smoothness: consecutive-sample BC
  cons <- data.frame(sink = s, from = head(ids, -1), to = tail(ids, -1),
                     gap = diff(m$Day),
                     bc = bc[cbind(head(ids, -1), tail(ids, -1))])
  cons <- cons %>% filter(gap > 0)          # drop same-day replicate pairs
  consec_all[[s]] <- cons
  comp_rows[[s]] <- data.frame(
    sink = s,
    persist_day1_mean = mean(d_day1),
    persist_week1ref_mean = mean(d_wk1),
    consec_all_mean = mean(cons$bc), consec_all_median = median(cons$bc),
    consec_1day_mean = mean(cons$bc[cons$gap == 1]),
    consec_1day_n = sum(cons$gap == 1))
}
comp <- bind_rows(comp_rows); print(comp)
cons <- bind_rows(consec_all)
w1 <- wilcox.test(bc ~ sink, data = cons %>% filter(gap == 1))
cat(sprintf("Consecutive-day (1-day gap) BC, A vs B: Wilcoxon W=%.0f, p=%.4g\n",
            w1$statistic, w1$p.value))

# dispersion around each sink's centroid (temporal variability, baseline-free)
bd <- betadisper(as.dist(bc), factor(meta$sink))
pt <- permutest(bd, permutations = 999)
cat("\nDistance to sink centroid (betadisper):\n")
print(tapply(bd$distances, meta$sink, function(x) c(mean = mean(x), sd = sd(x))))
print(pt$tab)

# robustness of consecutive BC to the rarefaction draw (50 draws)
set.seed(2026)
draws <- t(replicate(50, {
  r <- rrarefy(asv_t, 14700); b <- as.matrix(vegdist(r, "bray"))
  sapply(c("A", "B"), function(s) {
    m <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
    ids <- m$SampleID; g <- diff(m$Day)
    mean(b[cbind(head(ids, -1), tail(ids, -1))][g == 1])
  })
}))
cat("\nConsecutive-day BC across 50 rarefactions (mean [min-max]):\n")
print(apply(draws, 2, function(x) sprintf("%.3f [%.3f-%.3f]", mean(x), min(x), max(x))))
write.csv(comp, file.path(out, "stability_components.csv"), row.names = FALSE)
write.csv(cons, file.path(out, "consecutive_bc_pairs.csv"), row.names = FALSE)

################################################################################
# C/D. TIME SERIES on the exact Table 1 series (rare_beta_div_dfs)
################################################################################
load(file.path(data_dir, "beta_div_graph_dfs.RData"))
t1 <- rare_beta_div_dfs %>% mutate(sink = sub("Sink ", "", sink_id)) %>%
  filter(time_point > 1)

ts_rows <- list()
for (s in c("A", "B")) {
  d <- t1 %>% filter(sink == s) %>% group_by(time_point) %>%
    summarise(distances = mean(distances), .groups = "drop") %>% arrange(time_point)
  x <- d$distances
  cat(sprintf("\n===== Sink %s (n=%d observed days; missing days: %s) =====\n", s,
              length(x), paste(setdiff(2:61, d$time_point), collapse = ",")))

  # C. stationarity (contiguous series, as originally analysed)
  adf  <- suppressWarnings(adf.test(x))
  kpL  <- suppressWarnings(kpss.test(x, null = "Level"))
  kpT  <- suppressWarnings(kpss.test(x, null = "Trend"))
  cat(sprintf("ADF: stat=%.2f p=%.3f | KPSS level: stat=%.3f p=%.3f | KPSS trend: stat=%.3f p=%.3f | ndiffs=%d\n",
              adf$statistic, adf$p.value, kpL$statistic, kpL$p.value,
              kpT$statistic, kpT$p.value, ndiffs(x)))

  # original (contiguous) for reference
  lb0 <- Box.test(x, lag = 5, type = "Ljung-Box")
  ar0 <- auto.arima(ts(x), seasonal = FALSE, stepwise = FALSE, approximation = FALSE)

  # D. gap-aware daily series (days 2..61, NA where missing)
  full <- rep(NA_real_, 60); full[d$time_point - 1] <- x
  acf_na <- acf(full, lag.max = 10, na.action = na.pass, plot = FALSE)$acf[2]
  xi <- na.approx(full, rule = 2)
  lb1 <- Box.test(xi, lag = 5, type = "Ljung-Box")
  acf_i <- acf(xi, lag.max = 10, plot = FALSE)$acf[2]
  ar1 <- auto.arima(ts(full), seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
  g <- gam(distances ~ s(time_point), data = d, method = "REML"); gs <- summary(g)

  # LFO-CV, original (contiguous) and gap-aware
  lfo <- function(series, obs_idx) {
    n_obs <- length(obs_idx); start <- floor(n_obs * 0.7) + 1; e <- c()
    for (k in start:n_obs) {
      tgt <- obs_idx[k]; train <- series[seq_len(tgt - 1)]
      h <- 1
      fit <- tryCatch(auto.arima(ts(train), seasonal = FALSE, max.p = 3, max.q = 3),
                      error = function(e) NULL)
      if (!is.null(fit)) e <- c(e, (series[tgt] - forecast(fit, h = h)$mean[h])^2)
    }
    sqrt(mean(e))
  }
  cv0 <- lfo(x, seq_along(x))
  cv1 <- lfo(full, which(!is.na(full)))

  ord <- function(a) paste0("ARIMA(", paste(arimaorder(a), collapse = ","), ")")
  cat(sprintf("Contiguous (original): lag1=%.3f LB chi2=%.2f p=%.4f %s RMSE=%.4f CV-RMSE=%.4f\n",
              acf(x, plot = FALSE)$acf[2], lb0$statistic, lb0$p.value, ord(ar0),
              accuracy(ar0)[1, "RMSE"], cv0))
  cat(sprintf("Gap-aware: lag1(NA-pass)=%.3f lag1(interp)=%.3f LB(interp) chi2=%.2f p=%.4f %s RMSE=%.4f CV-RMSE=%.4f\n",
              acf_na, acf_i, lb1$statistic, lb1$p.value, ord(ar1),
              accuracy(ar1)[1, "RMSE"], cv1))
  cat(sprintf("GAM (day as covariate): dev.expl=%.1f%% edf=%.2f p=%.3g\n",
              100 * gs$dev.expl, gs$s.table[1, "edf"], gs$s.table[1, "p-value"]))

  ts_rows[[s]] <- data.frame(sink = s, n = length(x),
    adf_stat = adf$statistic, adf_p = adf$p.value,
    kpss_level_stat = kpL$statistic, kpss_level_p = kpL$p.value,
    kpss_trend_stat = kpT$statistic, kpss_trend_p = kpT$p.value, ndiffs = ndiffs(x),
    orig_lag1 = acf(x, plot = FALSE)$acf[2], orig_LB_chi2 = lb0$statistic, orig_LB_p = lb0$p.value,
    orig_arima = ord(ar0), orig_cv_rmse = cv0,
    gap_lag1_napass = acf_na, gap_lag1_interp = acf_i,
    gap_LB_chi2 = lb1$statistic, gap_LB_p = lb1$p.value,
    gap_arima = ord(ar1), gap_arima_rmse = accuracy(ar1)[1, "RMSE"], gap_cv_rmse = cv1,
    gam_dev_expl = gs$dev.expl, gam_p = gs$s.table[1, "p-value"])
}
write.csv(bind_rows(ts_rows), file.path(out, "timeseries_stationarity_gapaware.csv"),
          row.names = FALSE)

################################################################################
# E. WEEKLY TOP-20 GENERA + ANAEROBE-ASSOCIATED GENERA (Fig. S3)
################################################################################
cat("\n===== E. Genera over time =====\n")
rel <- asv_rar / rowSums(asv_rar)
gen_rel <- t(rowsum(t(rel), genus))                # samples x genera
top20 <- names(sort(colMeans(gen_rel[, colnames(gen_rel) != "Unclassified"]),
                    decreasing = TRUE))[1:20]
cat("Top 20 genera:", paste(top20, collapse = ", "), "\n")

wk <- as.data.frame(gen_rel[, top20]) %>% mutate(SampleID = rownames(gen_rel)) %>%
  left_join(meta %>% select(SampleID, sink, Week), by = "SampleID") %>%
  pivot_longer(all_of(top20), names_to = "Genus", values_to = "rel") %>%
  group_by(sink, Week, Genus) %>% summarise(rel = mean(rel) * 100, .groups = "drop")
write.csv(wk, file.path(out, "weekly_top20_genera.csv"), row.names = FALSE)

anaer <- c("Desulfovibrio", "Pelosinus", "Dysgonomonas", "Bacteroides")
cat("Anaerobe genera present:", paste(intersect(anaer, colnames(gen_rel)), collapse = ", "), "\n")
an <- data.frame(SampleID = rownames(gen_rel),
                 rel = rowSums(gen_rel[, intersect(anaer, colnames(gen_rel)), drop = FALSE]) * 100) %>%
  left_join(meta %>% select(SampleID, sink, Day, Week), by = "SampleID")
for (s in c("A", "B")) {
  d <- an %>% filter(sink == s)
  st <- suppressWarnings(cor.test(d$Day, d$rel, method = "spearman"))
  cat(sprintf("Sink %s anaerobe-genera rel. abund vs day: Spearman rho=%.3f p=%.4g; week1 mean=%.2f%%, week9 mean=%.2f%%, overall mean=%.2f%%\n",
              s, st$estimate, st$p.value, mean(d$rel[d$Week == 1]),
              mean(d$rel[d$Week == 9]), mean(d$rel)))
}
wa <- wilcox.test(rel ~ sink, data = an %>% filter(Week == 1))
cat(sprintf("Week 1 only, anaerobe genera A vs B: Wilcoxon p=%.4g\n", wa$p.value))
print(an %>% group_by(sink, Week) %>% summarise(mean_rel = mean(rel), .groups = "drop") %>%
        pivot_wider(names_from = sink, values_from = mean_rel) %>% as.data.frame())

# --- figure: heatmap (single-hue sequential) + anaerobe trajectory panel
gen_order <- wk %>% group_by(Genus) %>% summarise(m = mean(rel)) %>% arrange(m) %>% pull(Genus)
wk$Genus <- factor(wk$Genus, levels = gen_order)
wk$label <- ifelse(wk$Genus %in% anaer, paste0(wk$Genus, " *"), as.character(wk$Genus))
lab_map <- setNames(ifelse(gen_order %in% anaer, paste0(gen_order, " *"), gen_order), gen_order)
wk$sink_lab <- paste("Sink", wk$sink)

pA <- ggplot(wk, aes(factor(Week), Genus, fill = rel)) +
  geom_tile(color = "white", linewidth = 0.6) +
  facet_wrap(~sink_lab) +
  scale_fill_gradient(low = "#f2f0f7", high = "#3f007d", trans = "sqrt",
                      breaks = c(1, 5, 10, 20, 30), name = "Mean relative\nabundance (%)") +
  scale_y_discrete(labels = function(x) parse(text = sapply(x, function(g)
    if (g %in% anaer) sprintf("italic('%s')~'*'", g) else sprintf("italic('%s')", g)))) +
  labs(x = "Week", y = NULL, title = "A") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"))

an$sink_lab <- paste("Sink", an$sink)
pB <- ggplot(an, aes(Day, rel, color = sink_lab)) +
  geom_line(linewidth = 0.5, alpha = 0.5) +
  geom_point(size = 1.6) +
  geom_smooth(method = "loess", se = TRUE, span = 0.75, linewidth = 1, formula = y ~ x,
              aes(fill = sink_lab), alpha = 0.15) +
  scale_color_manual(values = c("Sink A" = COL_A, "Sink B" = COL_B), name = NULL) +
  scale_fill_manual(values = c("Sink A" = COL_A, "Sink B" = COL_B), guide = "none") +
  labs(x = "Day", y = "Relative abundance (%)",
       title = "B",
       subtitle = "Summed anaerobe-associated genera (*): Desulfovibrio, Pelosinus, Dysgonomonas, Bacteroides") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 8))

fig <- pA / pB + plot_layout(heights = c(2.2, 1))
ggsave(file.path(out, "Figure_S3_weekly_genera.pdf"), fig, width = 8, height = 9.5)
ggsave(file.path(out, "Figure_S3_weekly_genera.png"), fig, width = 8, height = 9.5, dpi = 200)

sink()
