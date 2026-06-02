library(ggplot2)
library(dplyr)
library(readr)

# LD decay within gene binned
setwd("Popgenome/Results")

# Load either AMA1 or CelTOS
ld <- read_csv("PfAMA1_LD_pairs_new_main.csv")

ld$Population <- recode(ld$Population,
                            "EB" = "Ebonyi",
                            "CR" = "Cross River")

# Compute SNP distance
ld <- ld %>%
  mutate(distance = abs(pos2 - pos1)) %>%
  filter(!is.na(r2), r2 >= 0, distance > 0)

# Mean r² by distance bin
bin_size <- 5
ld_decay <- ld %>%
  mutate(dist_bin = floor(distance / bin_size) * bin_size) %>%
  group_by(Population, dist_bin) %>%
  summarise(mean_r2 = mean(r2, na.rm = TRUE), .groups = "drop")

pop_colors <- c(
  "Ebonyi" = "#1F77B4FF",       
  "Cross River" = "#FF7F0EFF"  
)

# Plot LD decay
ggplot(ld_decay, aes(x = dist_bin, y = mean_r2, color = Population)) +
  geom_point(alpha = 0.9, size = 1.2) +
  geom_smooth(method = "loess", se = FALSE, span = 0.4) +
  theme_bw(base_size = 14) +
  theme_minimal(base_size = 14) +
  labs(
    title = "PfAMA1 LD Decay Plot",
    x = "Distance between SNPs (bp)",
    y = expression(Mean~LD~(r^2))
  ) +
  scale_color_manual(values = pop_colors) +
  theme(legend.position = "top")




# -----------------------------------------------
# pairwise LD (r²) of concatenated genes  per population heatmap
# -----------------------------------------------

# LD decay btw genes
library(ggplot2)
library(dplyr)
library(readr)
library(patchwork)

setwd("Popgenome/Results")
ld <- read_csv("LD_pairs.csv", col_types = cols())

# Filter out NA values
ld <- ld %>% filter(!is.na(r2), r2 >= 0)

# Basic summaries
ld %>% group_by(region) %>%
  summarize(n_pairs = n(),
            mean_r2 = mean(r2, na.rm=TRUE),
            median_r2 = median(r2, na.rm=TRUE),
            prop_r2_gt_0.3 = mean(r2 > 0.3, na.rm=TRUE))

maf_threshold <- 0.01  

ld_filtered <- ld %>%
  filter(maf1 >= maf_threshold, maf2 >= maf_threshold)

ld_filtered <- ld_filtered %>%
  filter(maf1 >= maf_threshold,
         maf2 >= maf_threshold,
         n_pairs >= 5) 

bin_size <- 50  

ld_binned <- ld_filtered %>%
  filter(!is.na(r2), r2 >= 0) %>%
  mutate(
    pos1_bin = floor(pos1 / bin_size) * bin_size,
    pos2_bin = floor(pos2 / bin_size) * bin_size
  ) %>%
  group_by(Population, region, pos1_bin, pos2_bin) %>%
  summarise(mean_r2 = mean(r2, na.rm = TRUE), .groups = "drop")



AMA1_len <- 1317  

# Create per-population heatmaps
plot_ld_heatmap <- function(df, pop_label, AMA1_len) {
  ggplot(df, aes(x = pos1_bin, y = pos2_bin, fill = mean_r2)) +
    geom_tile() +
    scale_fill_gradientn(
      colours = c("red", "blue"),
      limits = c(0, 1),
      name = expression(LD~(r^2))
    ) +
    coord_fixed(clip = "off") +
    theme_minimal(base_size = 13) +
    theme(plot.margin = margin(10, 10, 30, 10)) +
    labs(
      title = paste("LD (r²) –", pop_label),
      x = "SNP position",
      y = "SNP position"
    ) +
    geom_vline(xintercept = AMA1_len, linetype = "dashed", color = "black") +
    geom_hline(yintercept = AMA1_len, linetype = "dashed", color = "black") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    annotate("text", x = AMA1_len/2, y = max(df$pos2_bin)*1.02,
             label = "PfAMA1", size = 4, vjust = -0.5, fontface = "bold") +
    annotate("text", x = AMA1_len + (max(df$pos1_bin)-AMA1_len)/2,
             y = max(df$pos2_bin)*1.02,
             label = "PfCelTOS", size = 4, vjust = -0.5, fontface = "bold")
}


# Generate and combine plots
p_eb <- plot_ld_heatmap(ld_binned %>% filter(Population == "EB"), "EB", AMA1_len)
p_cr <- plot_ld_heatmap(ld_binned %>% filter(Population == "CR"), "CR", AMA1_len)

# Combine using patchwork
(p_eb | p_cr) +
  plot_annotation(title = "Pairwise LD (r²) across PfAMA1 and PfCelTOS by Population")





















