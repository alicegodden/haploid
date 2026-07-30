# visualise all chromsomes/LGs from lepwrap3
# stats to see if any enrichment - none found- see chr_level_full_analysis.R


############################################################
# Faceted pedigree transmission network -- all chromosomes
# Node color/size = paternal crossover count for that individual
# on that chromosome (not a single marker's allele -- avoids the
# missingness problem of visualizing raw genotypes genome-wide)
############################################################

library(data.table)
library(igraph)
library(ggraph)
library(tidygraph)
library(dplyr)

############################################################
# 1. Pedigree edges (as before)
############################################################

ped_raw <- readLines("lepmap_pedigree.txt")
ped_fields <- strsplit(ped_raw, "\t")

family <- ped_fields[[1]][-c(1,2)]
sample <- ped_fields[[2]][-c(1,2)]
father <- ped_fields[[3]][-c(1,2)]
mother <- ped_fields[[4]][-c(1,2)]

ped_long <- data.table(family = family, sample = sample, father = father, mother = mother)
ped_long[, is_founder := (father == "0" & mother == "0")]

edges <- rbindlist(list(
  ped_long[father != "0", .(from = father, to = sample, parent_type = "paternal")],
  ped_long[mother != "0", .(from = mother, to = sample, parent_type = "maternal")]
))

all_individuals <- unique(ped_long$sample)

############################################################
# 2. Treatment (as before)
############################################################

ped_trt <- fread("pedigree_with_sample_ids.csv")
sire_treatment <- unique(ped_trt[, .(SAMPLE_ID = FATHER, Treatment)])

node_treatment <- data.table(sample = all_individuals)
node_treatment <- merge(node_treatment, ped_trt[, .(SAMPLE_ID, Treatment)],
                         by.x = "sample", by.y = "SAMPLE_ID", all.x = TRUE)
node_treatment <- merge(node_treatment, sire_treatment,
                         by.x = "sample", by.y = "SAMPLE_ID", all.x = TRUE, suffixes = c("", "_sire"))
node_treatment[is.na(Treatment), Treatment := Treatment_sire]
node_treatment[, Treatment_sire := NULL]

# Dams (female founders) have no Treatment of their own (SAT/LAT is a
# sire-only property) -- give them an explicit label instead of NA,
# so every node color in the plot has a matching legend entry
node_treatment[is.na(Treatment), Treatment := "Dam"]
node_treatment[, Treatment := factor(Treatment, levels = c("SAT", "LAT", "Dam"))]

############################################################
# 3. Crossover counts per individual per chromosome
#    (reuse validated crossover_calls_v3_both_parents.csv if you
#     regenerated it, or crossover_calls_v2.csv from the original map)
############################################################

crossovers <- fread("results/crossover_calls_v2.csv")   # adjust filename if different
if ("parent_of_origin" %in% names(crossovers)) {
  crossovers <- crossovers[parent_of_origin == "paternal"]
}

xo_counts <- crossovers[, .(n_crossovers = .N), by = .(SAMPLE_ID, chr)]

chr_ids <- sort(unique(xo_counts$chr))

# compute GLOBAL size range across all chromosomes up front -- each
# panel must use identical scale breaks/limits, or patchwork's
# guides="collect" creates separate (seemingly duplicate) legends
# instead of merging them into one
global_max_xo <- max(xo_counts$n_crossovers, na.rm = TRUE)
size_breaks <- pretty(c(0, global_max_xo), n = 4)
size_breaks <- size_breaks[size_breaks >= 0 & size_breaks <= global_max_xo]

############################################################
# 4. Build one graph per chromosome, combine into a faceted plot
############################################################

plot_list <- list()

for (cc in chr_ids) {

  chr_xo <- xo_counts[chr == cc]

  nodes <- data.table(name = all_individuals)
  nodes <- merge(nodes, node_treatment, by.x = "name", by.y = "sample", all.x = TRUE)
  nodes <- merge(nodes, chr_xo[, .(SAMPLE_ID, n_crossovers)],
                 by.x = "name", by.y = "SAMPLE_ID", all.x = TRUE)
  nodes[is.na(n_crossovers), n_crossovers := 0]
  nodes[, is_founder := name %in% ped_long[is_founder == TRUE]$sample]
  nodes[, chr := cc]

  graph <- tbl_graph(nodes = nodes, edges = edges, directed = TRUE)

  # Build the tree layout manually so we can stagger overlapping
  # offspring by Treatment (SAT nodes nudged up, LAT nodes nudged
  # down) -- otherwise all offspring sit on one flat row and
  # overlapping siblings are impossible to distinguish
  layout_df <- create_layout(graph, layout = "tree")

  stagger_amount <- 0.18
  layout_df$y[layout_df$is_founder == FALSE & layout_df$Treatment == "SAT"] <-
    layout_df$y[layout_df$is_founder == FALSE & layout_df$Treatment == "SAT"] + stagger_amount
  layout_df$y[layout_df$is_founder == FALSE & layout_df$Treatment == "LAT"] <-
    layout_df$y[layout_df$is_founder == FALSE & layout_df$Treatment == "LAT"] - stagger_amount

  p <- ggraph(layout_df) +
    geom_edge_diagonal(aes(color = parent_type), alpha = 0.5, width = 0.5) +
    geom_node_point(aes(shape = is_founder, fill = Treatment, size = n_crossovers), color = "black", stroke = 0.3) +
    scale_edge_color_manual(values = c(paternal = "#2166AC", maternal = "#B2182B"), name = "Transmission") +
    scale_shape_manual(values = c(`TRUE` = 24, `FALSE` = 21), guide = "none") +
    scale_fill_manual(values = c(SAT = "#1B9E77", LAT = "#D95F02", Dam = "grey70"), name = "Group") +
    scale_size_continuous(name = "Crossovers", range = c(2, 9),
                           limits = c(0, global_max_xo), breaks = size_breaks) +
    theme_graph(base_family = "sans", base_size = 16) +
    theme(plot.title = element_text(size = 18, face = "bold")) +
    labs(title = paste0("chr", cc))

  plot_list[[as.character(cc)]] <- p
}

library(patchwork)
combined <- wrap_plots(plot_list, ncol = 5, guides = "collect") +
  plot_annotation(
    title = "Pedigree transmission network across all chromosomes",
    subtitle = "Fill = Treatment group (SAT/LAT/Dam) | Size = paternal crossover count (same scale across all panels) | Triangle = founder | Edge color = paternal (blue) vs maternal (red) transmission",
    theme = theme(
      plot.title = element_text(size = 22, face = "bold"),
      plot.subtitle = element_text(size = 15)
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 16),
    legend.key.size = unit(1.3, "cm"),
    legend.box = "vertical"
  ) &
  guides(
    fill = guide_legend(nrow = 1, override.aes = list(size = 6, shape = 21)),
    edge_colour = guide_legend(nrow = 1, override.aes = list(edge_width = 3, edge_alpha = 1)),
    size = guide_legend(nrow = 1)
  )

ggsave("figures/pedigree_network_all_chromosomes.pdf", combined, width = 26, height = 20, limitsize = FALSE)

message("Saved: figures/pedigree_network_all_chromosomes.pdf")
