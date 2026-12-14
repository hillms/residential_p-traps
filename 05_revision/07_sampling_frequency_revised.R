################################################################################
# Sampling-frequency analysis, revised for Microbiology Spectrum revision
# Changes from ../sampling_frequency_analysis.R:
#  - series = Bray-Curtis distance to the mean of week-1 samples (days 8-61),
#    not distance to the single day-1 sample (baseline artifact, see CLAUDE.md)
#  - subsampling by calendar day (every k-th day from a random offset; days
#    without a sample are simply absent), not every k-th available sample
#  - all k possible start days enumerated at interval k
#  - detection reported as the PROPORTION of subsamples with p < 0.05
#    (averaging p-values is not meaningful)
#  - adds a baseline-free test: time-decay Mantel test on the subsampled set
#  - adds consecutive-sample turnover (BC between successive retained samples)
################################################################################
suppressMessages({library(vegan); library(dplyr); library(tidyr); library(ggplot2)
  library(mgcv); library(forecast); library(patchwork)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sink(file.path(out, "sampling_frequency_revised_output.txt"), split = TRUE)

asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))])
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700)
meta <- meta[match(rownames(a), meta$SampleID), ]; meta$sink <- sub("Sink ","",meta$Sink)
bc <- as.matrix(vegdist(a, "bray"))

intervals <- c(1, 2, 3, 5, 7, 14); n_reps <- 50
set.seed(42)
res <- list(); reps_all <- list()
for (s in c("A","B")) {
  mm <- meta %>% filter(sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]
  later <- mm %>% filter(Week > 1) %>% group_by(Day) %>% slice(1) %>% ungroup()  # one sample per day
  later$y <- sapply(later$SampleID, function(x) mean(bc[x, wk1]))
  for (k in intervals) {
    offs <- 0:(k - 1)   # every possible starting day
    for (o in offs) {
      d <- later %>% filter((Day - 8 - o) %% k == 0) %>% arrange(Day)
      n <- nrow(d); if (n < 4) next
      y <- d$y
      g <- tryCatch(summary(gam(y ~ s(Day, k = min(10, n - 1)), data = d, method = "REML")),
                    error = function(e) NULL)
      lb_p <- if (n >= 8) Box.test(y, lag = min(5, floor(n/3)), type = "Ljung-Box")$p.value else NA
      mt <- tryCatch(mantel(as.dist(bc[d$SampleID, d$SampleID]), dist(d$Day),
                            method = "spearman", permutations = 199), error = function(e) NULL)
      cvr <- NA
      if (n >= 10) {
        e <- c()
        for (i in (floor(n * 0.7) + 1):n) {
          f <- tryCatch(auto.arima(ts(y[1:(i-1)]), seasonal = FALSE, max.p = 3, max.q = 3),
                        error = function(e) NULL)
          if (!is.null(f)) e <- c(e, (y[i] - forecast(f, h = 1)$mean[1])^2)
        }
        cvr <- sqrt(mean(e))
      }
      turn <- mean(bc[cbind(head(d$SampleID, -1), tail(d$SampleID, -1))])
      reps_all[[length(reps_all) + 1]] <- data.frame(sink = s, interval = k, offset = o, n = n,
        cv = 100 * sd(y) / mean(y), mssd = mean(diff(y)^2), turnover = turn,
        gam_dev = if (is.null(g)) NA else 100 * g$dev.expl,
        gam_sig = if (is.null(g)) NA else g$s.table[1, "p-value"] < 0.05,
        acf1 = if (n >= 8) acf(y, plot = FALSE)$acf[2] else NA,
        lb_sig = lb_p < 0.05,
        mantel_r = if (is.null(mt)) NA else mt$statistic,
        mantel_sig = if (is.null(mt)) NA else mt$signif < 0.05,
        cv_rmse = cvr)
    }
  }
}
reps <- bind_rows(reps_all)
summ <- reps %>% group_by(sink, interval) %>%
  summarise(n = round(mean(n)), cv = mean(cv), mssd = mean(mssd), turnover = mean(turnover),
            gam_dev = mean(gam_dev, na.rm = TRUE), gam_detect = mean(gam_sig, na.rm = TRUE),
            acf1 = mean(acf1, na.rm = TRUE), lb_detect = mean(lb_sig, na.rm = TRUE),
            mantel_r = mean(mantel_r, na.rm = TRUE), mantel_detect = mean(mantel_sig, na.rm = TRUE),
            cv_rmse = mean(cv_rmse, na.rm = TRUE), .groups = "drop")
options(width = 200); print(as.data.frame(summ), digits = 3)
write.csv(reps, file.path(out, "sampling_frequency_revised_reps.csv"), row.names = FALSE)
write.csv(summ, file.path(out, "sampling_frequency_revised_summary.csv"), row.names = FALSE)

# Figure: detection rate of temporal structure vs sampling interval
pl <- summ %>% select(sink, interval, gam_detect, lb_detect, mantel_detect) %>%
  pivot_longer(-c(sink, interval), names_to = "test", values_to = "detect") %>%
  mutate(test = recode(test, gam_detect = "Temporal trend (GAM)",
                       lb_detect = "Autocorrelation (Ljung-Box)",
                       mantel_detect = "Time-decay (Mantel)"),
         Sink = paste("Sink", sink))
p <- ggplot(pl, aes(interval, 100 * detect, color = Sink)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
  facet_wrap(~test) +
  scale_color_manual(values = c("Sink A" = "#4575b4", "Sink B" = "#1a9850"), name = NULL) +
  scale_x_continuous(breaks = intervals, labels = paste0(intervals, "d")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Sampling interval", y = "Subsamples with p < 0.05 (%)",
       caption = "All possible start days per interval; dissimilarity to week-1 community, days 8-61") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out, "sampling_frequency_revised.pdf"), p, width = 8, height = 3.6)
ggsave(file.path(out, "sampling_frequency_revised.png"), p, width = 8, height = 3.6, dpi = 200)
sink()
