#### Written by Luke Proud 12/8/2026
### this script downloads the PLINK software (https://www.cog-genomics.org/plink/)
#### It also creates the genotype matrix, does quality control (filters for MAF and missingness), applys pruning to reduce linkage between loci, Then runs the epistatis scan using PLINK, at the end it creates a genotype matrix for the 5 SNPs that are significant in the epiGWAS

### creates folder to install plink
cd /home/user/P00_Final_Project/BIOM5350_final_project/software
# Download the Linux 64-bit PLINK 1.9 binary
wget https://s3.amazonaws.com/plink1-assets/plink_linux_x86_64_20241022.zip
# Unzip
unzip plink_linux_x86_64_20241022.zip
# Make executable
chmod +x plink
./plink --version
echo 'export PATH="$HOME/P00_Final_Project/BIOM5350_final_project/software:$PATH"' >> ~/.bashrc
source ~/.bashrc



##### convert VCF into input format for epiGWAS
### look at VCF
zcat /home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2.vcf.gz | grep '^#CHROM'
zcat /home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2.vcf.gz | grep '^#CHROM' | awk '{print NF-9}'

##### filters out samples for which I do not have genotypic data
plink \
  --bfile ../data/dgrp2_raw \
  --keep ../data/lifespan_samples.keep \
  --allow-extra-chr \
  --make-bed \
  --out ../data/dgrp2_lifespan

# Number of samples
wc -l ../data/dgrp2_lifespan.fam

# Number of variants
wc -l ../data/dgrp2_lifespan.bim

# Inspect chromosome distribution
awk '{print $1}' ../data/dgrp2_lifespan.bim | sort | uniq -c

# Inspect variant types and IDs
head ../data/dgrp2_lifespan.bim

##### creates the genotype matrix and runs quality control
plink \
  --bfile ../data/dgrp2_lifespan \
  --allow-extra-chr \
  --snps-only just-acgt \
  --make-bed \
  --out ../data/dgrp2_lifespan_snps

wc -l ../data/dgrp2_lifespan_snps.bim

plink \
  --bfile ../data/dgrp2_lifespan_snps \
  --allow-extra-chr \
  --missing \
  --freq \
  --het \
  --out ../data/dgrp2_lifespan_qc
  

head ../data/dgrp2_lifespan_qc.lmiss
head ../data/dgrp2_lifespan_qc.imiss
head ../data/dgrp2_lifespan_qc.frq
head ../data/dgrp2_lifespan_qc.het



###### create a filtered genotype matix 
plink \
  --bfile ../data/dgrp2_lifespan_snps \
  --allow-extra-chr \
  --maf 0.05 \
  --geno 0.05 \
  --make-bed \
  --out ../data/dgrp2_lifespan_qc05


#### assess per genotype missingness
plink \
  --bfile ../data/dgrp2_lifespan_qc05 \
  --allow-extra-chr \
  --missing \
  --out ../data/dgrp2_lifespan_qc05_missing
  
##### add phenotype data to genetic data
plink \
  --bfile ../data/dgrp2_lifespan_qc05 \
  --pheno ../data/lifespan_standard_female.txt \
  --pheno-name lifespan \
  --allow-extra-chr \
  --allow-no-sex \
  --make-bed \
  --out ../data/dgrp2_lifespan_pheno
  
##### switch to just the main autosomes instead of all chr to avoid sex specific interactions 
plink \
  --bfile ../data/dgrp2_lifespan_pheno \
  --chr 2L 2R 3L 3R \
  --allow-extra-chr \
  --make-bed \
  --out ../data/dgrp2_lifespan_autosomes


#### LD pruning
for chr in 2L 2R 3L 3R
do
  plink \
    --bfile ../data/dgrp2_lifespan_autosomes \
    --chr "$chr" \
    --allow-extra-chr \
    --indep-pairwise 50 5 0.05 \
    --out "../data/prune_${chr}"
done

#### combine outputs
cat ../data/prune_*.prune.in > ../data/dgrp2_lifespan_pruned.snplist

#### number of retained SNPs
wc -l ../data/dgrp2_lifespan_pruned.snplist



##### make pruned dataset
plink \
  --bfile ../data/dgrp2_lifespan_autosomes \
  --extract ../data/dgrp2_lifespan_pruned.snplist \
  --allow-extra-chr \
  --make-bed \
  --out ../data/dgrp2_lifespan_pruned
wc -l ../data/dgrp2_lifespan_pruned.bim
wc -l ../data/dgrp2_lifespan_pruned.fam


###### Run Plink
for i in $(seq 1 10)
do
  echo "Running epistasis chunk $i of 10"

  time plink \
    --bfile ../data/dgrp2_lifespan_pruned \
    --allow-extra-chr \
    --allow-no-sex \
    --epistasis \
    --epi1 0.0001 \
    --parallel "$i" 10 \
    --threads 15 \
    --out ../data/epistasis_full
done

######## there was an issue with chunk 10 so i reran it with this code using fewer threads and less memory 
time plink \
  --bfile ../data/dgrp2_lifespan_pruned \
  --allow-extra-chr \
  --allow-no-sex \
  --epistasis \
  --epi1 0.0001 \
  --parallel 10 10 \
  --memory 3000 \
  --threads 2 \
  --out ../data/epistasis_full


#### concatonate files
head -n 1 ../data/epistasis_full.epi.qt.1 \
  > ../data/epistasis_full.epi.qt

for i in $(seq 1 10)
do
  tail -n +2 "../data/epistasis_full.epi.qt.$i" \
    >> ../data/epistasis_full.epi.qt
done

plink \
  --epistasis-summary-merge ../data/epistasis_full.epi.qt 10 \
  --out ../data/epistasis_full_merged

##### verify outputs are not empty
ls -lh ../data/epistasis_full.epi.qt.*

wc -l \
  ../data/epistasis_full.epi.qt \
  ../data/epistasis_full_merged.epi.qt.summary
  
  
  
  
  
#### analysis of the 5 snps interactions that beat bonferonni correction
plink \
  --bfile ../data/dgrp2_lifespan_pruned \
  --extract ../data/top5_interaction_snps.txt \
  --recode A \
  --allow-extra-chr \
  --allow-no-sex \
  --out ../data/top5_interaction_genotypes
