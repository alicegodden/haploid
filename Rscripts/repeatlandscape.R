# Title: Plotting repeatlandscape from repeatmasker divsum files
# Author: Dr. Alice M. Godden

# step 1 - generate trimmed divsum files
# Load necessary libraries
library(dplyr)
library(readr)

# Define the directory containing the original divsum files
input_dir <- "~/Desktop/Projects/Haploid selection project/2025/repeatlandscape/F3Ldivsum"
output_dir <- "~/Desktop/Projects/Haploid selection project/2025/repeatlandscape/F3Ldivsum/cleaned_divsum"

# Create the output directory if it doesn't exist
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# Get a list of all divsum files in the directory
divsum_files <- list.files(input_dir, pattern = "\\.divsum$", full.names = TRUE)


# Function to clean a divsum file
clean_divsum <- function(file_path, output_dir) {
  # Read the file
  lines <- readLines(file_path)
  
  # Find the line index where "Coverage for each repeat class and divergence (Kimura)" occurs
  start_index <- grep("Coverage for each repeat class and divergence \\(Kimura\\)", lines)
  
  # If the line is found, keep only the lines after it
  if (length(start_index) > 0) {
    cleaned_lines <- lines[(start_index + 1):length(lines)]
    
    # Write to a new file in the cleaned divsum directory
    output_file <- file.path(output_dir, basename(file_path))
    writeLines(cleaned_lines, output_file)
    
    print(paste("Cleaned file saved:", output_file))
  } else {
    print(paste("Skipping file (header not found):", file_path))
  }
}

# Apply the cleaning function to all divsum files
for (file in divsum_files) {
  clean_divsum(file, output_dir)
}

print("Cleaning process completed!")

# step 2 - plot all cleaned divsums in one plot
# Load libraries
# Load necessary libraries
# Load necessary libraries
library(ggplot2)
library(dplyr)
library(readr)
library(tidyr)
library(viridis)
library(ggsci)

# Define path to the cleaned divsum files
divsum_files <- list.files(path = "~/Desktop/Projects/Haploid selection project/2025/repeatlandscape/F3Ldivsum/cleaned_divsum", pattern = "*.divsum", full.names = TRUE)

# Stop if no files are found
if (length(divsum_files) == 0) {
  stop("Error: No .divsum files found in the specified directory!")
}

# Define genome size
genome_size <- 1373471384  # Adjust if needed

# Function to process each divsum file
process_divsum <- function(file) {
  # Read file (assuming space-delimited)
  df <- read_delim(file, delim = " ", col_types = cols())
  
  # Extract sample name from filename
  sample_name <- gsub(".*/|\\.divsum$", "", file) 
  df$Sample <- sample_name  # Add sample column
  
  # Convert from wide to long format (melt)
  df_long <- pivot_longer(df, cols = -c(Div, Sample), names_to = "Repeat_Type", values_to = "Count")
  
  # Normalize counts
  df_long <- df_long %>%
    mutate(Normalized = (Count / genome_size) * 100)
  
  return(df_long)
}

# Process all divsum files
plot_df <- bind_rows(lapply(divsum_files, process_divsum))

# Assign TE categories (Grouping by major TE type)
plot_df$Group <- ifelse(grepl("DNA", plot_df$Repeat_Type), "DNA",
                     ifelse(grepl("LINE", plot_df$Repeat_Type), "LINE",
                            ifelse(grepl("LTR", plot_df$Repeat_Type), "LTR",
                                   ifelse(grepl("SINE", plot_df$Repeat_Type), "SINE",
                                          ifelse(grepl("RC", plot_df$Repeat_Type), "RC",
                                                 ifelse(grepl("Satellite", plot_df$Repeat_Type), "Satellite",
                                                        ifelse(grepl("Retrotransposon", plot_df$Repeat_Type), "Retrotransposon", NA)))))))


# Remove any rows where Group is NA (unclassified TEs)
plot_df <- filter(plot_df, !is.na(Group))

# Generate the plot, coloring by TE group
ggplot(plot_df, aes(x = Div, y = Normalized, color = Group, group = interaction(Sample, Repeat_Type))) +
  geom_line(size = 0.8, alpha = 0.4) +  # Transparent lines for clarity
  scale_color_npg() +  # Other options: "Set2", "Set3", "Dark2", "Paired", "Pastel1"
  ylim(0, 15) +
# Distinct colors per TE group
  theme_bw() +
  xlab("Kimura Substitution Level (CpG adjusted)") +
  ylab("Percent of Genome (%)") +
  labs(color = "TE family") +
  ggtitle("Repeat Landscape for F3L samples") +  # Add title
  coord_cartesian(xlim = c(0, 30)) +
  theme(axis.text = element_text(size = 11, face = "bold", color = "black"), 
        axis.title = element_text(size = 12, face = "bold"),
        # Add legend.text to set legend text properties
        legend.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"))

