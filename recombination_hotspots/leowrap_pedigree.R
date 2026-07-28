############################################################
# READ ORIGINAL LEPMAP PEDIGREE
############################################################
library(tidyverse)
ped <- read.table(
  "lepmap_pedigree.txt",
  header = FALSE,
  fill = TRUE,
  stringsAsFactors = FALSE
)

# sample IDs are on row 2
sample_ids <- as.character(unlist(ped[2, ]))

############################################################
# READ METADATA
############################################################

meta <- read.csv(
  "pedigree_with_sample_ids.csv",
  stringsAsFactors = FALSE
)

############################################################
# FOUNDER SAMPLES
############################################################

founders <- meta$SAMPLE_ID[
  meta$Treatment == "FOUNDERS"
]

############################################################
# SAT AND LAT OFFSPRING
############################################################

lat_offspring <- meta$SAMPLE_ID[
  meta$Treatment == "LAT"
]

sat_offspring <- meta$SAMPLE_ID[
  meta$Treatment == "SAT"
]

############################################################
# CREATE SAMPLE LISTS
############################################################

lat_keep <- unique(
  c(
    founders,
    lat_offspring
  )
)

sat_keep <- unique(
  c(
    founders,
    sat_offspring
  )
)

############################################################
# CREATE LAT PEDIGREE
############################################################

lat_cols <- c(
  1,
  2,
  which(sample_ids %in% lat_keep)
)

ped_lat <- ped[, lat_cols]

write.table(
  ped_lat,
  "LAT_pedigree_lepmap.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

############################################################
# CREATE SAT PEDIGREE
############################################################

sat_cols <- c(
  1,
  2,
  which(sample_ids %in% sat_keep)
)

ped_sat <- ped[, sat_cols]

write.table(
  ped_sat,
  "SAT_pedigree_lepmap.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

############################################################
# CHECKS
############################################################

cat("Founders:", length(founders), "\n")
cat("LAT offspring:", length(lat_offspring), "\n")
cat("SAT offspring:", length(sat_offspring), "\n\n")

cat("LAT pedigree dimensions:\n")
print(dim(ped_lat))

cat("\nSAT pedigree dimensions:\n")
print(dim(ped_sat))

cat("\nFirst two rows of LAT pedigree:\n")
print(ped_lat[1:2, 1:10])

cat("\nFirst two rows of SAT pedigree:\n")
print(ped_sat[1:2, 1:10])
