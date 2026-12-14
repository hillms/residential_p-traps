################################################################################
# Revised Figure 2 (Microbiology Spectrum revision)
#  A: Bray-Curtis dissimilarity to week-1 community over time + GAM fit (95% CI)
#  B: Dissimilarity between samples on consecutive days (turnover)
#  C: Autocorrelation function of the panel-A series (lags 1-10)
################################################################################
suppressMessages({library(vegan); library(dplyr); library(ggplot2); library(mgcv)
  library(patchwork)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
COL <- c("Sink A" = "#4575b4", "Sink B" = "#1a9850")

asv_table <- read.delim(file.path(data_dir, "mctoolsr_asv_table_MSH.txt"), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "sink_metadata_MSH_60days.txt")) %>% filter(Sink %in% c("Sink A","Sink B"))
m <- as.matrix(asv_table[, intersect(meta$SampleID, colnames(asv_table))])
a <- t(m); a <- a[rowSums(a) >= 14700, ]; set.seed(123); a <- rrarefy(a, 14700)
meta <- meta[match(rownames(a), meta$SampleID), ]
bc <- as.matrix(vegdist(a, "bray"))

ser <- list(); cons <- list(); acfs <- list(); fits <- list()
for (s in c("Sink A","Sink B")) {
  mm <- meta %>% filter(Sink == s) %>% arrange(Day, SampleID)
  wk1 <- mm$SampleID[mm$Week == 1]
  d <- mm %>% filter(Week > 1) %>% group_by(Day) %>% slice(1) %>% ungroup()
  d$y <- sapply(d$SampleID, function(x) mean(bc[x, wk1])); d$Sink <- s
  ser[[s]] <- d
  g <- gam(y ~ s(Day, k = 10), data = d, method = "REML")
  nd <- data.frame(Day = seq(min(d$Day), max(d$Day), by = 0.5))
  pr <- predict(g, nd, se.fit = TRUE)
  fits[[s]] <- data.frame(nd, fit = pr$fit, lo = pr$fit - 1.96 * pr$se.fit,
                          hi = pr$fit + 1.96 * pr$se.fit, Sink = s)
  ids <- mm$SampleID; dd <- mm$Day
  cons[[s]] <- data.frame(Day = tail(dd, -1), gap = diff(dd),
                          bc = bc[cbind(head(ids, -1), tail(ids, -1))], Sink = s) %>% filter(gap == 1, Day >= 9)  # both days in 8-61, as in Table 1
  ac <- acf(d$y, lag.max = 10, plot = FALSE)
  acfs[[s]] <- data.frame(lag = 1:10, acf = ac$acf[2:11], ci = 1.96 / sqrt(nrow(d)), Sink = s)
}
ser <- bind_rows(ser); fits <- bind_rows(fits); cons <- bind_rows(cons); acfs <- bind_rows(acfs)

th <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
  legend.position = "none", plot.title = element_text(face = "bold"),
  strip.background = element_blank(), strip.text = element_text(face = "bold"))

pA <- ggplot() +
  geom_ribbon(data = fits, aes(Day, ymin = lo, ymax = hi, fill = Sink), alpha = 0.18) +
  geom_line(data = ser, aes(Day, y, color = Sink), linewidth = 0.4, alpha = 0.6) +
  geom_point(data = ser, aes(Day, y, color = Sink), size = 1.4) +
  geom_line(data = fits, aes(Day, fit, color = Sink), linewidth = 1) +
  facet_wrap(~Sink) + scale_color_manual(values = COL) + scale_fill_manual(values = COL) +
  labs(x = "Day", y = "Dissimilarity to week-1\ncommunity (Bray-Curtis)", title = "A") + th

pB <- ggplot(cons, aes(Day, bc, color = Sink)) +
  geom_point(size = 1.6) +  # no connecting lines: pairs are not contiguous
  geom_hline(data = cons %>% group_by(Sink) %>% summarise(m = mean(bc)),
             aes(yintercept = m, color = Sink), linetype = "dashed") +
  facet_wrap(~Sink) + scale_color_manual(values = COL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Day", y = "Dissimilarity between\nconsecutive days (Bray-Curtis)", title = "B") + th

pC <- ggplot(acfs, aes(lag, acf, fill = Sink)) +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_hline(aes(yintercept = ci), linetype = "dashed", color = "grey40") +
  geom_hline(aes(yintercept = -ci), linetype = "dashed", color = "grey40") +
  geom_col(width = 0.6) + facet_wrap(~Sink) + scale_fill_manual(values = COL) +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Lag (samples)", y = "Autocorrelation", title = "C") + th

fig <- pA / pB / pC
ggsave(file.path(out, "Figure_2_revised.pdf"), fig, width = 7.5, height = 8.5)
ggsave(file.path(out, "Figure_2_revised.png"), fig, width = 7.5, height = 8.5, dpi = 200)
cat("Consecutive-day pairs:", table(cons$Sink), "\n")
