# Title:
# Author:

# first must window- 
# Make sure the output directory exists
mkdir -p window

# Loop over all .vcf files in the current directory
for vcf in *.vcf; do
    # Get the base name without .vcf
    base=$(basename "$vcf" .vcf)

    # Run bedtools window with your parameters
    bedtools window \
        -b /gpfs/home/nfv16zpu/beetle/retroseq/Tcas5.2_TE.0.tab.bed \
        -a "$vcf" \
        -v \
        -w 100 \
        -header \
        > "window/${base}_win100.vcf"

    echo "Processed: $vcf → window/${base}_win100.vcf"
done

# now to filter for high quality confident calls
import sys
import os

def filter_vcf(input_vcf, output_vcf):
    """
    Filters a VCF file based on GQ and FL values and writes the result to a new file.
    """
    try:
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
                fields = data_line.strip().split('\t')
                
                # Ensure there are enough fields to avoid index errors
                if len(fields) < 10:
                    sys.stderr.write(f"Warning: Skipping malformed line in {input_vcf} (fewer than 10 fields): {data_line.strip()}\n")
                    continue

                format_field = fields[8]
                format_values = fields[9].split(':')

                try:
                    gq_index = format_field.split(':').index('GQ')
                    fl_index = format_field.split(':').index('FL')

                    gq_value = float(format_values[gq_index])
                    fl_value = int(format_values[fl_index])
                except ValueError as e:
                    sys.stderr.write(f"Warning: Missing GQ or FL in FORMAT field for line in {input_vcf}. Skipping line. Error: {e}\n")
                    continue
                except IndexError as e:
                    sys.stderr.write(f"Warning: FORMAT values and fields do not match for line in {input_vcf}. Skipping line. Error: {e}\n")
                    continue

                # Filter based on specified criteria
                if gq_value >= 200 and fl_value >= 8:
                    outfile.write(data_line)

            print(f"Filtered data has been written to {output_vcf}")
            
    except FileNotFoundError:
        sys.stderr.write(f"Error: Input file not found: {input_vcf}\n")
        sys.exit(1)
    except Exception as e:
        sys.stderr.write(f"An unexpected error occurred: {e}\n")
        sys.exit(1)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: python filter_vcf.py <input_vcf_file> <output_vcf_file>\n")
        sys.exit(1)

    input_vcf_arg = sys.argv[1]
    output_vcf_arg = sys.argv[2]
    
    filter_vcf(input_vcf_arg, output_vcf_arg)
