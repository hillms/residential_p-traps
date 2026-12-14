################################################################################
# Revised Table 1 (Microbiology Spectrum revision)
# Series: Bray-Curtis distance of each sample (days 8-61, one per day) to the
# mean of that sink's week-1 samples. Rarefied 14,700 (seed 123).
################################################################################
suppressMessages({library(vegan); library(dplyr); library(mgcv); library(forecast)
  library(tseries); library(zoo)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "table1_revised_output.txt"), split = TRUE)

asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))])
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700)
meta <- meta[match(rownames(a), meta$SampleID), ]; meta$sink <- sub("Sink ","",meta$Sink)
bc <- as.matrix(vegdist(a, "bray"))

f3 <- function(x) formatC(x, format = "f", digits = 3)
fp <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))
set.seed(1)
col <- list(); series <- list(); consec <- list()
for (s in c("A","B")) {
  mm <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]
  d <- mm %>% filter(Week > 1) %>% group_by(Day) %>% slice(1) %>% ungroup()
  d$y <- sapply(d$SampleID, function(x) mean(bc[x, wk1])); y <- d$y; n <- length(y)
  series[[s]] <- d
  ids <- d$SampleID; gap <- diff(d$Day)
  cb <- bc[cbind(head(ids, -1), tail(ids, -1))][gap == 1]; consec[[s]] <- cb
  lb <- Box.test(y, lag = 5, type = "Ljung-Box")
  g <- summary(gam(y ~ s(Day, k = 10), data = d, method = "REML"))
  mt <- mantel(as.dist(bc[ids, ids]), dist(d$Day), method = "spearman", permutations = 999)
  kp <- suppressWarnings(kpss.test(y, null = "Level"))
  full <- rep(NA_real_, 61); full[d$Day] <- y; full <- full[8:61]
  ar <- auto.arima(ts(full), seasonal = FALSE, max.p = 3, max.q = 3, stepwise = FALSE, approximation = FALSE)
  obs <- which(!is.na(full)); e <- c()
  for (k in obs[(floor(length(obs) * 0.7) + 1):length(obs)]) {
    fit <- tryCatch(auto.arima(ts(full[1:(k-1)]), seasonal = FALSE, max.p = 3, max.q = 3),
                    error = function(e) NULL)
    if (!is.null(fit)) e <- c(e, (full[k] - forecast(fit, h = 1)$mean[1])^2)
  }
  rmse <- sqrt(mean(e))
  col[[s]] <- c(
    n = n,
    persist = sprintf("%s ± %s", f3(mean(y)), f3(sd(y))),
    cv = formatC(100 * sd(y) / mean(y), format = "f", digits = 1),
    centroid = NA,
    consec = sprintf("%s ± %s (n = %d)", f3(mean(cb)), f3(sd(cb)), length(cb)),
    mssd = formatC(mean(diff(y)^2), format = "f", digits = 4),
    acf1 = f3(acf(y, plot = FALSE)$acf[2]),
    lb = sprintf("%.2f (p %s)", lb$statistic, ifelse(lb$p.value < 0.001, "< 0.001", paste("=", fp(lb$p.value)))),
    gam = sprintf("%.1f%% (edf %.2f, p %s)", 100 * g$dev.expl, g$s.table[1, "edf"],
                  ifelse(g$s.table[1, "p-value"] < 0.001, "< 0.001", paste("=", fp(g$s.table[1, "p-value"])))),
    mantel = sprintf("%.3f (p %s)", mt$statistic, ifelse(mt$signif < 0.001, "< 0.001", paste("=", fp(mt$signif)))),
    kpss = sprintf("p %s; %d difference(s)", ifelse(kp$p.value <= 0.01, "≤ 0.01", paste("=", fp(kp$p.value))), ndiffs(y)),
    arima = paste0("ARIMA(", paste(arimaorder(ar), collapse = ","), ")"),
    rmse = f3(rmse),
    rmse_rel = formatC(rmse / sd(y), format = "f", digits = 2))
}
# between-sink comparisons
bd <- betadisper(as.dist(bc), factor(meta$sink)); pd <- permutest(bd, permutations = 999)
cent <- tapply(bd$distances, meta$sink, function(x) sprintf("%s ± %s", f3(mean(x)), f3(sd(x))))
col$A["centroid"] <- cent["A"]; col$B["centroid"] <- cent["B"]
wp <- wilcox.test(consec$A, consec$B)$p.value
wpers <- wilcox.test(series$A$y, series$B$y)$p.value
p_comp <- c(n = "", persist = fp(wpers), cv = "", centroid = fp(pd$tab$`Pr(>F)`[1]),
            consec = fp(wp), mssd = "", acf1 = "", lb = "", gam = "", mantel = "", kpss = "",
            arima = "", rmse = "", rmse_rel = "")

labels <- c(
  n = "Samples (days 8–61)",
  persist = "Mean dissimilarity to week-1 community (± SD)",
  cv = "Coefficient of variation of dissimilarity to week 1 (%)",
  centroid = "Mean distance to sink centroid, all samples (± SD)",
  consec = "Dissimilarity between samples on consecutive days (± SD)",
  mssd = "Mean squared successive difference",
  acf1 = "Lag-1 autocorrelation",
  lb = "Ljung-Box χ² (lag 5)",
  gam = "GAM: deviance explained by time",
  mantel = "Time-decay: Mantel r (dissimilarity vs. days apart)",
  kpss = "Stationarity: KPSS level test; differences required",
  rmse = "Leave-future-out cross-validation RMSE",
  rmse_rel = "Cross-validation RMSE / SD of series")
section <- c(n = "", persist = "Persistence", cv = "Variability", centroid = "Variability",
             consec = "Turnover and smoothness", mssd = "Turnover and smoothness",
             acf1 = "Temporal structure", lb = "Temporal structure", gam = "Temporal structure",
             mantel = "Temporal structure", kpss = "Temporal structure",
             arima = "Predictability", rmse = "Predictability", rmse_rel = "Predictability")
tab <- data.frame(Property = section[names(labels)], Metric = labels,
                  `Sink A` = col$A[names(labels)], `Sink B` = col$B[names(labels)],
                  `A vs. B p` = p_comp[names(labels)], check.names = FALSE, row.names = NULL)
print(tab, right = FALSE)
write.csv(tab, file.path(out, "Table1_revised.csv"), row.names = FALSE, fileEncoding = "UTF-8")
sink()
