# Title : Tajima's D and FST genome wide zebrafish
# Author : Dr. Alice M. Godden

# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)

# Read the Tajima's D data
file_path_tajima <- "Taj_F1S_F0_100kbwindow.Tajima.D"
tajima_data <- read.table(file_path_tajima, header = TRUE, sep = "\t")

# Read the FST data
file_path_fst <- "FST_data.txt"
fst_data <- read.table(file_path_fst, header = TRUE, sep = "\t")

# Filter to only chromosomes 1-25
chromosomes_to_plot <- as.character(1:25)
tajima_data <- tajima_data %>% filter(CHROM %in% chromosomes_to_plot)
fst_data <- fst_data %>% filter(CHROM %in% chromosomes_to_plot)

# Convert CHROM to factor for correct ordering
tajima_data$CHROM <- factor(tajima_data$CHROM, levels = chromosomes_to_plot)
fst_data$CHROM <- factor(fst_data$CHROM, levels = chromosomes_to_plot)

# Merge Tajima's D and FST data by CHROM and BIN_START
merged_data <- full_join(
  tajima_data %>% select(CHROM, BIN_START, TajimaD),
  fst_data %>% select(CHROM, BIN_START, WEIGHTED_FST),
  by = c("CHROM", "BIN_START")
)

# Rescale FST values to match Tajima's D range
max_fst <- 0.5  # Maximum value for FST
merged_data <- merged_data %>%
  mutate(FST_SCALED = WEIGHTED_FST * (max(merged_data$TajimaD, na.rm = TRUE) / max_fst))

# Extract points where FST_SCALED > 1
highlighted_data <- merged_data %>% filter(FST_SCALED > 1)

# Add a grouping column for color mapping in legend
merged_data <- merged_data %>%
  mutate(
    FST_GROUP = case_when(
      FST_SCALED > 1 ~ "FST > 0.1",
      TRUE ~ "FST"
    )
  )

# Filter data for FST lines (exclude FST_SCALED > 1 for the line)
line_data <- merged_data %>% filter(FST_SCALED <= 1)
# Add a new column for alpha mapping
merged_data <- merged_data %>%
  mutate(
    ALPHA_GROUP = case_when(
      FST_GROUP == "FST > 0.1" ~ 1.0, # Full opacity for gold points
      FST_GROUP == "FST" ~ 0.2,      # Semi-transparent for dark red points
      TRUE ~ 0.5
    )
  )
# Create the plot
plot <- ggplot() +
  # Tajima's D points
  geom_point(
    data = merged_data,
    aes(x = BIN_START, y = TajimaD, color = "Tajima's D"),
    size = 0.5, alpha = 0.2
  ) +
  # FST points with separate alpha levels
  geom_point(
    data = merged_data,
    aes(x = BIN_START, y = FST_SCALED, color = FST_GROUP, alpha = ALPHA_GROUP),
    size = 1.0
  ) +
  # Add labels and scales
  scale_y_continuous(
    name = "Tajima's D",
    sec.axis = sec_axis(~ . * (max_fst / max(merged_data$TajimaD, na.rm = TRUE)),
                        name = "FST (0-0.5)")
  ) +
  scale_color_manual(
    values = c("Tajima's D" = "steelblue", "FST" = "darkred", "FST > 0.1" = "orange"),
    name = ""  # Custom legend title
  ) +
  scale_alpha_continuous(guide = "none") + # Hide alpha legend
  labs(
    title = "Tajima's D and FST Across Zebrafish Chromosomes (F1S v F0)",
    x = "Genomic Position",
    color = "Metric"
  ) +
  guides(color = guide_legend(override.aes = list(size = 4))) + # Increase legend point size
  theme_minimal(base_size = 14) +                   # Clean theme
  facet_wrap(~CHROM, scales = "free_x", ncol = 5) + # Facet by chromosome in 5x5 grid
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(color = "black", size = 10, face = "bold"),
    axis.text.y.right = element_text(color = "darkred", size = 10, face = "bold"), # Right y-axis text
    axis.text.x = element_text(color = "black", size = 6),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    strip.text = element_text(size = 10, face = "bold"), # Chromosome labels
    legend.position = "top" # Place legend above
  )

# Save the plot as a high-resolution file
ggsave("TajimasD_and_FST_F1S_F0.png", plot, width = 15, height = 10, dpi = 300)

# Print the plot
print(plot)
