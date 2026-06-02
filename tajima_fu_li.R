


df_windows <- read.csv("Results/tajima_fu_li_windows.csv", header = TRUE)

library(dplyr)

# ── Input assumptions ──────────────────────────────────────────────
# df_windows columns:
# locus | window_start | window_end | Population | n.segregating.sites |
# Tajima.D | Fu.Li.D | Fu.Li.F

# ── Summarize window-based neutrality stats per gene & population ──
gene_from_windows <- df_windows %>%
  group_by(locus, Population) %>%
  summarize(
    n_windows = n(),
    
    # Tajima's D summaries
    mean_TajD   = mean(Tajima.D, na.rm = TRUE),
    median_TajD = median(Tajima.D, na.rm = TRUE),
    sd_TajD     = sd(Tajima.D, na.rm = TRUE),
    max_TajD    = max(Tajima.D, na.rm = TRUE),
    min_TajD    = min(Tajima.D, na.rm = TRUE),
    prop_TajD_pos = sum(Tajima.D > 2, na.rm = TRUE) / n(),
    prop_TajD_neg = sum(Tajima.D < -2, na.rm = TRUE) / n(),
    weighted_mean_TajD = ifelse(sum(n.segregating.sites, na.rm = TRUE) > 0,
                                sum(Tajima.D * n.segregating.sites, na.rm = TRUE) /
                                  sum(n.segregating.sites, na.rm = TRUE),
                                NA_real_),
    
    # Fu & Li's D summaries
    mean_FuLiD   = mean(Fu.Li.D, na.rm = TRUE),
    median_FuLiD = median(Fu.Li.D, na.rm = TRUE),
    sd_FuLiD     = sd(Fu.Li.D, na.rm = TRUE),
    max_FuLiD    = max(Fu.Li.D, na.rm = TRUE),
    min_FuLiD    = min(Fu.Li.D, na.rm = TRUE),
    prop_FuLiD_pos = sum(Fu.Li.D > 2, na.rm = TRUE) / n(),
    prop_FuLiD_neg = sum(Fu.Li.D < -2, na.rm = TRUE) / n(),
    weighted_mean_FuLiD = ifelse(sum(n.segregating.sites, na.rm = TRUE) > 0,
                                 sum(Fu.Li.D * n.segregating.sites, na.rm = TRUE) /
                                   sum(n.segregating.sites, na.rm = TRUE),
                                 NA_real_),
    
    # Fu & Li's F summaries
    mean_FuLiF   = mean(Fu.Li.F, na.rm = TRUE),
    median_FuLiF = median(Fu.Li.F, na.rm = TRUE),
    sd_FuLiF     = sd(Fu.Li.F, na.rm = TRUE),
    max_FuLiF    = max(Fu.Li.F, na.rm = TRUE),
    min_FuLiF    = min(Fu.Li.F, na.rm = TRUE),
    prop_FuLiF_pos = sum(Fu.Li.F > 2, na.rm = TRUE) / n(),
    prop_FuLiF_neg = sum(Fu.Li.F < -2, na.rm = TRUE) / n(),
    weighted_mean_FuLiF = ifelse(sum(n.segregating.sites, na.rm = TRUE) > 0,
                                 sum(Fu.Li.F * n.segregating.sites, na.rm = TRUE) /
                                   sum(n.segregating.sites, na.rm = TRUE),
                                 NA_real_),
    
    total_sites = sum(n.segregating.sites, na.rm = TRUE)
  ) %>%
  ungroup()

# ── Preview summarized output ───────────────────────────────────────
print(gene_from_windows, n = Inf)









# plot neutrality test
library(tidyverse)
library(patchwork)
df_windows <- read.csv("Results/tajima_fu_li_windows.csv", header = TRUE)

# --- 1. Prepare and fix window sorting ---
df_long <- df_windows %>%
  mutate(
    # Extract numeric window start for sorting
    window_mid = as.numeric(window_start) + ((as.numeric(window_end) - as.numeric(window_start)) / 2),
    window_label = paste0(window_start, "-", window_end),
    Population = factor(Population, levels = sort(unique(Population)))
  ) %>%
  pivot_longer(
    cols = c(Tajima.D, Fu.Li.D, Fu.Li.F),
    names_to = "Test",
    values_to = "Value"
  )

# --- 2. Order window labels properly ---
df_long <- df_long %>%
  arrange(locus, window_mid) %>%
  group_by(locus) %>%
  mutate(window_label = factor(window_label, levels = unique(window_label))) %>%
  ungroup()

df_long$Test <- factor(df_long$Test, levels = c("Tajima.D", "Fu.Li.D", "Fu.Li.F"))

# --- 3. Plot all genes together with black borders and ordered windows ---
p_all <- ggplot(df_long, aes(x = window_label, y = Population, fill = Value)) +
  geom_tile(color = "black", linewidth = 0.2) +  # thin black border
  geom_text(aes(label = round(Value, 2)), size = 3, color = "black") +
  facet_grid(Test ~ locus, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(
    low = "red", mid = "white", high = "blue",
    midpoint = 0,
    name = "Statistic"
  ) +
  labs(
    title = "Neutrality Tests Across Genes and Populations, and Windows",
    x = "Genomic window (bp)",
    y = "Population"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text.x = element_text(face = "bold", size = 11),
    strip.text.y = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold",size = 8),
    axis.text.y = element_text(face = "bold", size = 9),
    panel.grid = element_blank(),
    legend.position = "right"
  )

# --- 4. Save high-quality output ---
ggsave("NeutralityTests_AllGenes_Heatmap.png", p_all, width = 12, height = 8, dpi = 400)


