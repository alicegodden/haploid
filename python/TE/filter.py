# Title:
# Author:

# first must window- 
/gpfs/home/nfv16zpu/beetle/retroseq/Tcas5.2_TE.bed


bedtools window -b  /gpfs/home/nfv16zpu/tes_aug22/PKG-UOE.AG.ENQ-5178.A.01_24_LITE_R0893_S0001-S0024/tegff3/transposon_fasta_files/beds/GRCz11_tes_combined_sorted.bed -a F1LATmerged.vcf -v -w 100 -header >> F1LATmerged_win100.vcf

# Make sure the output directory exists
mkdir -p window

# Loop over all .vcf files in the current directory
for vcf in *.vcf; do
    # Get the base name without .vcf
    base=$(basename "$vcf" .vcf)

    # Run bedtools window with your parameters
    bedtools window \
        -b /gpfs/home/nfv16zpu/tes_aug22/PKG-UOE.AG.ENQ-5178.A.01_24_LITE_R0893_S0001-S0024/tegff3/transposon_fasta_files/beds/GRCz11_tes_combined_sorted.bed \
        -a "$vcf" \
        -v \
        -w 100 \
        -header \
        > "window/${base}_win100.vcf"

    echo "Processed: $vcf → window/${base}_win100.vcf"
done



def filter_vcf(input_vcf, output_vcf):
    with open(input_vcf, 'r') as infile, open(output_vcf, 'w') as outfile:
        header_lines = []
        data_lines = []

        # Read header lines and data lines
        for line in infile:
            if line.startswith('#'):
                header_lines.append(line)
            else:
                data_lines.append(line)

        # Write header lines to the output file
        for header_line in header_lines:
            outfile.write(header_line)

        # Write filtered data rows to the output file
        for data_line in data_lines:
            if 'HIGH' in data_line.lower():
                outfile.write(data_line)

    print(f"Filtered data has been written to {output_vcf}")


# Replace these with your actual input and output filenames
input_vcf = 'deletionsonly_snpeff_male_allchrs.eff.vcf'
output_vcf = 'highmod_male_del_allchrs.eff.vcf'

filter_vcf(input_vcf, output_vcf)
