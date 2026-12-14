# Baseline-free checks of temporal structure (R1.3)
#  (1) GAM + Ljung-Box on distance-to-week-1-reference series
#  (2) Time-decay: Mantel test of BC vs |day difference| within each sink
suppressMessages({library(vegan); library(dplyr); library(mgcv); library(zoo)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "baseline_free_output.txt"), split = TRUE)
asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))])
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700)
meta <- meta[match(rownames(a), meta$SampleID), ]; meta$sink <- sub("Sink ","",meta$Sink)
bc <- as.matrix(vegdist(a, "bray"))
for (s in c("A","B")) {
  mm <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]; later <- mm %>% filter(Week > 1)
  y <- sapply(later$SampleID, function(x) mean(bc[x, wk1]))
  d <- data.frame(day = later$Day, y = y) %>% group_by(day) %>% summarise(y = mean(y))
  g <- summary(gam(y ~ s(day, k = 10), data = d, method = "REML"))
  full <- rep(NA, 61); full[d$day] <- d$y; xi <- na.approx(full[min(d$day):61], rule = 2)
  lb <- Box.test(d$y, lag = 5, type = "Ljung-Box"); lbi <- Box.test(xi, lag = 5, type = "Ljung-Box")
  ids <- mm$SampleID
  dd <- as.matrix(dist(mm$Day)); mt <- mantel(as.dist(bc[ids, ids]), as.dist(dd), method = "spearman", permutations = 999)
  cat(sprintf("Sink %s | week-1-ref series: mean=%.3f CV=%.1f%% lag1=%.3f LB p=%.4f (interp p=%.4f) GAM dev=%.1f%% p=%.3g | time-decay Mantel r=%.3f p=%.3f\n",
      s, mean(d$y), 100*sd(d$y)/mean(d$y), acf(d$y, plot=FALSE)$acf[2], lb$p.value, lbi$p.value,
      100*g$dev.expl, g$s.table[1,"p-value"], mt$statistic, mt$signif))
}
sink()
