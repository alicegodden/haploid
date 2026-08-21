Contained here are the files needed to generate and run LepMap3 with our data and configuration.
lepmap_pedigree.txt is the final product, generated with make_pedigree.sh

LepWrap failed to resolve recombination and visualise mapping.

vcf file was filtered as follows-

# Biallelic SNPs only
bcftools view \
-v snps \
-m2 -M2 \
mydata.vcf \
-Ou | \

# Quality/depth filters
bcftools filter \
-i 'QUAL>=30 && INFO/DP>=5 && INFO/DP<=50' \
-Ov > filtered_tmp.vcf

# Missingness and MAF
vcftools \
--vcf filtered_tmp.vcf \
--max-missing 0.90 \
--maf 0.05 \
--recode \
--out filtered_final


# finally 
vcftools \
--vcf filtered_final.recode.vcf \
--thin 1000 \
--recode \
--out filtered_thinned
