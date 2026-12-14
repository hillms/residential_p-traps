# Sensitivity of Table 1 CV / MSSD to the choice of baseline (R1.3)
suppressMessages({library(vegan); library(dplyr)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "baseline_sensitivity_output.txt"), split = TRUE)
asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))])
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700)
meta <- meta[match(rownames(a), meta$SampleID), ]; meta$sink <- sub("Sink ","",meta$Sink)
bc <- as.matrix(vegdist(a, "bray"))
met <- function(x) c(mean = mean(x), CV = 100*sd(x)/mean(x), MSSD = mean(diff(x)^2))
res <- list()
for (s in c("A","B")) {
  mm <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]; later <- mm %>% filter(Week > 1)
  for (b in wk1) res[[length(res)+1]] <- data.frame(sink=s, baseline=paste0("day ", mm$Day[mm$SampleID==b]),
                                                    t(met(bc[b, later$SampleID])))
  res[[length(res)+1]] <- data.frame(sink=s, baseline="mean of week 1",
                                     t(met(sapply(later$SampleID, function(x) mean(bc[x, wk1])))))
  # baseline-free: distance to own sink centroid in PCoA space is in revision_analyses.R
}
r <- bind_rows(res); print(r, digits = 3)
write.csv(r, file.path(out, "baseline_sensitivity.csv"), row.names = FALSE)
cat("\nDay-1 sample of each sink vs all other samples of that sink: mean BC\n")
for (s in c("A","B")) { mm <- meta %>% filter(sink == s) %>% arrange(Day)
  cat(s, ": day-1 =", round(mean(bc[mm$SampleID[1], mm$SampleID[-1]]),3),
      "| typical sample (median of per-sample means) =",
      round(median(sapply(mm$SampleID, function(x) mean(bc[x, setdiff(mm$SampleID, x)]))),3), "\n") }
sink()
