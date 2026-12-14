# Fig. S4 from sampling_frequency_revised_summary.csv (no embedded caption)
suppressMessages({library(dplyr); library(tidyr); library(ggplot2)})
# Run from the repository root. Inputs (not included; see README):
#   data/mctoolsr_asv_table_MSH.txt, data/sink_metadata_MSH_60days.txt,
#   data/beta_div_graph_dfs.RData (from 02_diversity_analysis/beta_diversity.R)
data_dir <- "data"; out <- file.path("output", "revision")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
summ <- read.csv(file.path(out, "sampling_frequency_revised_summary.csv"))
pl <- summ %>% select(sink, interval, lb_detect, gam_detect, mantel_detect) %>%
  pivot_longer(-c(sink, interval), names_to = "test", values_to = "detect") %>%
  mutate(test = factor(recode(test, lb_detect = "Autocorrelation (Ljung-Box)", gam_detect = "Temporal trend (GAM)",
                              mantel_detect = "Time decay (Mantel)"),
                       levels = c("Autocorrelation (Ljung-Box)", "Temporal trend (GAM)", "Time decay (Mantel)")),
         Sink = paste("Sink", sink))
p <- ggplot(pl %>% filter(!is.na(detect)), aes(interval, 100 * detect, color = Sink)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) + facet_wrap(~test) +
  scale_color_manual(values = c("Sink A" = "#4575b4", "Sink B" = "#1a9850"), name = NULL) +
  scale_x_continuous(breaks = c(1, 2, 3, 5, 7, 14), labels = paste0(c(1, 2, 3, 5, 7, 14), "d")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Sampling interval", y = "Subsamples with p < 0.05 (%)") +
  theme_bw(base_size = 10) + theme(legend.position = "top", panel.grid.minor = element_blank(),
    strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out, "Figure_S4_sampling_frequency.pdf"), p, width = 8, height = 3.4)
ggsave(file.path(out, "Figure_S4_sampling_frequency.png"), p, width = 8, height = 3.4, dpi = 200)
