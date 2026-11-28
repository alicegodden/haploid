
# 🧬 RepeatMasker Pipeline for De Novo Assemblies
# Not used in the paper but retained here for others
This repository documents a full workflow for processing Illumina paired-end reads into de novo assemblies, annotating repetitive elements with RepeatMasker, computing divergence summaries, and converting `.divsum` files into clean CSVs.

---

## 📘 Pipeline Overview

This workflow performs:

1. Trim raw reads (`fastp`)
2. Merge multi-lane FASTQs
3. De novo assembly using **MEGAHIT**
4. Clean assembled FASTA for RepeatMasker
5. Run **RepeatMasker**
6. Generate divergence statistics with `calcDivergenceFromAlign.pl`
7. Convert `.divsum` → `.csv` using R

---

```bash
## 🧼 Step 1 — Trim Reads (fastp)
fastp \
  -i sample_R1.fastq.gz \
  -I sample_R2.fastq.gz \
  -o sample_R1.trimmed.fastq.gz \
  -O sample_R2.trimmed.fastq.gz \
  --detect_adapter_for_pe \
  --thread 4


## 🔗 Step 2 — Merge FASTQs Across Lanes
SAMPLE_NUM=$(printf "%02d" ${SLURM_ARRAY_TASK_ID})
SAMPLE_ID="S00${SAMPLE_NUM}"

find "${PARENT_DIR}" -type f -name "*${SAMPLE_ID}*_R1.fastq.gz" \
  | sort | xargs cat > "${OUTPUT_DIR}/${SAMPLE_ID}_R1_merged.fastq.gz"

find "${PARENT_DIR}" -type f -name "*${SAMPLE_ID}*_R2.fastq.gz" \
  | sort | xargs cat > "${OUTPUT_DIR}/${SAMPLE_ID}_R2_merged.fastq.gz"


## 🧩 Step 3 — De Novo Assembly (MEGAHIT)

megahit \
  -1 ${base}_R1_merged.trimmed.fq.gz \
  -2 ${base}_R2_merged.trimmed.fq.gz \
  -o assemblies_megahit4589/${base} \
  -t $SLURM_CPUS_PER_TASK


## 🧽 Step 4 — Clean FASTA for RepeatMasker

grep -E '^>|^[ATCGNatcgn]+$' "$FULL_FILE_PATH" \
  > "${FULL_FILE_PATH}.clean"
mv "${FULL_FILE_PATH}.clean" "$FULL_FILE_PATH"


## 🧬 Step 5 — Run RepeatMasker

RepeatMasker "$FULL_FILE_PATH" \
  -species zebrafish \
  -pa 5 \
  -dir "${FILE_OUTPUT_DIR}" \
  -s \
  -a \
  -nolow \
  -no_is \
  > "${FILE_OUTPUT_DIR}/repeatmasker_run.log" 2>&1

## 📊 Step 6 — Calculate Divergence (calcDivergenceFromAlign.pl)
Load environment

module load RepeatMasker/4.1.1
module load RepeatModeler/2.0.3
module load perl
export PERL5LIB="/gpfs/software/ada/RepeatMasker/4.1.1/RepeatMasker/Libraries"

Process .align files:

find "$PARENT_DIR" -type f -name "*.align" | while read -r align_file; do
    align_dir=$(dirname "$align_file")
    file_basename=$(basename "$align_file" .align)
    output_file="${align_dir}/${file_basename}.divsum"
    perl "$PERL_SCRIPT" -s "$output_file" "$align_file"
done


## 📄 Step 7 — Convert .divsum → .csv (R Script)

folder_path <- "~/Desktop/Projects/thermal stress/denovo_assembly_dnaseq_RM_Slow"

files <- list.files(folder_path, pattern = "\\.divsum$", full.names = TRUE)

for (f in files) {
  lines <- readLines(f)
  start_idx <- grep("^\\s*Div", lines)[1]
  if (is.na(start_idx)) next
  lines <- lines[start_idx:length(lines)]
  df <- read.table(text = lines, header = TRUE, sep = "", stringsAsFactors = FALSE)
  header_line <- gsub("\\s+", " ", lines[1])
  data_lines <- apply(df, 1, function(row) paste(row, collapse = " "))
  writeLines(c(header_line, data_lines), sub("\\.divsum$", ".csv", f))
}


## 🏁 Outputs

MEGAHIT assemblies (*.contigs.fa)
RepeatMasker results (*.out, *.align, masked FASTA)
Divergence summaries (*.divsum)
Cleaned CSV versions of divergence tables


## 📌 Citations

MEGAHIT: Li et al., Bioinformatics (2015)
RepeatMasker: Smit, Hubley & Green (2013–2024)
