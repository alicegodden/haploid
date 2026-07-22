# making pedigree for lepMap3 analysis
# Create founder sex lookup
awk '
NR>1 && $1=="FOUNDERS" {
print $2 "\t" $5
}
' pedigree.txt > founder_sex.txt

# Create family-based pedigree
awk '
BEGIN{OFS="\t"}

FNR==NR {
sex[$1]=$2
next
}

FNR==1 { next }

$1=="FOUNDERS" { next }

{
fam=$1
fa=$3
mo=$4

if(fa!="0" && !(fam":"fa in seen)) {
seen[fam":"fa]=1
print fam,fa,0,0,sex[fa],0
}

if(mo!="0" && !(fam":"mo in seen)) {
seen[fam":"mo]=1
print fam,mo,0,0,sex[mo],0
}

print fam,$2,$3,$4,0,0
}
' founder_sex.txt pedigree.txt > pedigree_lepmap.txt

# Convert to 6-row LepMap format
awk '
BEGIN{OFS="\t"}

{
n++
fam[n]=$1
id[n]=$2
fa[n]=$3
mo[n]=$4
sx[n]=$5
ph[n]=$6
}

END{
printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",fam[i]
printf "\n"

printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",id[i]
printf "\n"

printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",fa[i]
printf "\n"

printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",mo[i]
printf "\n"

printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",sx[i]
printf "\n"

printf "CHR\tPOS"
for(i=1;i<=n;i++) printf "\t%s",ph[i]
printf "\n"
}
' pedigree_lepmap.txt > lepmap_pedigree.txt

# Sanity checks
echo "Rows:"
wc -l lepmap_pedigree.txt

echo
echo "Field counts:"
awk '{print NF}' lepmap_pedigree.txt

echo
echo "Sex row:"
sed -n '5p' lepmap_pedigree.txt | cut -c1-200
