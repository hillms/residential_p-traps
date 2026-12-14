# Table S2: sensitivity of temporal metrics to reference choice and missing-day handling
# + share of ASVs classified to genus / species in the final rarefied dataset
suppressMessages({library(vegan); library(dplyr); library(zoo); library(forecast); library(mgcv)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "tableS2_output.txt"), split = TRUE)
asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))]); rownames(m) <- asv_table$`OTU ID`
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700); a <- a[, colSums(a) > 0]
tax <- setNames(asv_table$taxonomy, asv_table$`OTU ID`)[colnames(a)]
g <- sub(".*g__([^;]*).*", "\\1", tax); sp <- sub(".*s__([^;]*).*", "\\1", tax)
okg <- grepl("g__", tax) & !grepl("unclassified|uncultured|^NA$|^$", trimws(g), ignore.case = TRUE)
oks <- grepl("s__", tax) & !grepl("unclassified|uncultured|^NA$|^$", trimws(sp), ignore.case = TRUE)
cat(sprintf("ASVs in rarefied sink samples: %d; genus-classified %.1f%%; species-classified %.1f%%\n",
            ncol(a), 100*mean(okg), 100*mean(oks)))
meta <- meta[match(rownames(a), meta$SampleID), ]; meta$sink <- sub("Sink ","",meta$Sink)
bc <- as.matrix(vegdist(a, "bray"))
lfo <- function(series) { obs <- which(!is.na(series)); e <- c()
  for (k in obs[(floor(length(obs)*0.7)+1):length(obs)]) {
    f <- tryCatch(auto.arima(ts(series[1:(k-1)]), seasonal = FALSE, max.p = 3, max.q = 3), error = function(e) NULL)
    if (!is.null(f)) e <- c(e, (series[k] - forecast(f, h = 1)$mean[1])^2) }
  sqrt(mean(e)) }
rows <- list()
for (s in c("A","B")) {
  mm <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]
  for (ref in c("First sample (original analysis)", "Mean of week-1 samples (revised)")) {
    if (startsWith(ref, "First")) { d <- mm %>% filter(Day > 1) %>% group_by(Day) %>% slice(1) %>% ungroup()
      d$y <- bc[mm$SampleID[1], d$SampleID]; first <- 2
    } else { d <- mm %>% filter(Week > 1) %>% group_by(Day) %>% slice(1) %>% ungroup()
      d$y <- sapply(d$SampleID, function(x) mean(bc[x, wk1])); first <- 8 }
    full <- rep(NA_real_, 61); full[d$Day] <- d$y; full <- full[first:61]
    for (gaps in c("Available samples treated as consecutive", "Missing days explicit")) {
      if (startsWith(gaps, "Available")) { y <- d$y; lb <- Box.test(y, lag = 5, type = "Ljung-Box"); a1 <- acf(y, plot = FALSE)$acf[2]; r <- lfo(y)
      } else { yi <- na.approx(full, rule = 2); lb <- Box.test(yi, lag = 5, type = "Ljung-Box"); a1 <- acf(yi, plot = FALSE)$acf[2]; r <- lfo(full) }
      gm <- summary(gam(y ~ s(Day, k = 10), data = d, method = "REML"))
      rows[[length(rows)+1]] <- data.frame(Sink = s, Reference = ref, `Missing days` = gaps, n = nrow(d),
        `Mean dissimilarity` = round(mean(d$y), 3), `CV (%)` = round(100*sd(d$y)/mean(d$y), 1),
        MSSD = signif(mean(diff(d$y)^2), 2), `Lag-1 ACF` = round(a1, 3),
        `Ljung-Box p` = signif(lb$p.value, 2), `GAM deviance (%)` = round(100*gm$dev.expl, 1),
        `GAM p` = signif(gm$s.table[1,"p-value"], 2), `CV-RMSE` = round(r, 3), check.names = FALSE)
    }
  }
}
tab <- bind_rows(rows); options(width = 220); print(tab, row.names = FALSE)
write.csv(tab, file.path(out, "TableS2_sensitivity.csv"), row.names = FALSE)
sink()
