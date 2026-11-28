# =====================================================================
# Build pedigree_F0F1.csv for the transmission test from the Lep-MAP pedigree
# (columns: family, individual, father, mother, sex, phenotype) and the F1 treatment lists.
#
# Inputs (same folder):
#   pedigree_lepmap.txt
#   popF1S.txt, popF1L.txt            (one F1 sample per line, as used for vcftools)
#   vcf_samples.txt                   (optional: bcftools query -l SNPSonly_362merged.recode.vcf.gz > vcf_samples.txt)
# Output:
#   pedigree_F0F1.csv   (sample,family,role,treatment)
# =====================================================================

ped <- read.delim("pedigree_lepmap.txt", header = FALSE, stringsAsFactors = FALSE,
                  colClasses = "character", fill = TRUE)
names(ped)[1:4] <- c("family", "sample", "father", "mother")
ped <- ped[ped$sample != "", ]

sat <- trimws(readLines("popF1S.txt")); sat <- sat[sat != ""]
lat <- trimws(readLines("popF1L.txt")); lat <- lat[lat != ""]

off <- ped[ped$father != "0" & ped$mother != "0", ]
off$treatment <- ifelse(off$sample %in% sat, "SAT", ifelse(off$sample %in% lat, "LAT", NA))

out <- rbind(
  unique(data.frame(sample = off$father, family = off$family, role = "sire", treatment = NA)),
  unique(data.frame(sample = off$mother, family = off$family, role = "dam",  treatment = NA)),
  data.frame(sample = off$sample, family = off$family, role = "offspring", treatment = off$treatment))
out <- out[order(out$family, match(out$role, c("sire", "dam", "offspring"))), ]
write.csv(out, "pedigree_F0F1.csv", row.names = FALSE, na = "NA")

# ---- checks ----
cat(sprintf("Families: %d; offspring in pedigree: %d\n", length(unique(off$family)), nrow(off)))
cat(sprintf("Offspring found in popF1S (SAT): %d; popF1L (LAT): %d; in neither: %d\n",
            sum(off$treatment == "SAT", na.rm = TRUE), sum(off$treatment == "LAT", na.rm = TRUE), sum(is.na(off$treatment))))
if (any(is.na(off$treatment))) cat("  Not in either list (first 10):", head(off$sample[is.na(off$treatment)], 10), "\n")
cat(sprintf("F1 fish in the treatment lists but not in the pedigree: %d of %d\n",
            sum(!c(sat, lat) %in% off$sample), length(c(sat, lat))))
cat("\nOffspring per family and treatment:\n")
print(table(off$family, factor(off$treatment, levels = c("SAT", "LAT")), useNA = "ifany"))
sires <- tapply(off$family, off$father, function(x) length(unique(x)))
if (any(sires > 1)) cat("\nSires used in more than one family:", paste(names(sires)[sires > 1], collapse = ", "), "\n")
if (file.exists("vcf_samples.txt")) {
  v <- trimws(readLines("vcf_samples.txt"))
  miss <- setdiff(out$sample, v)
  cat(sprintf("\nPedigree samples not found in the VCF: %d %s\n", length(miss),
              if (length(miss)) paste0("(", paste(head(miss, 10), collapse = ", "), ")") else "(good)"))
}
cat("\nSaved pedigree_F0F1.csv\n")
