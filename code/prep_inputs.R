#### Written by Luke Proud 12/8/2026
### This R script generates filtering files used to create the PLINK inputs

### libraries
library(tidyverse)

### load genotypic data
fam <- read.table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2_raw.fam",
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(fam) <- c("FID", "IID", "father", "mother", "sex", "phenotype")


### load phenotypic data
plink_pheno <- read.table(
  file = "/home/user/P00_Final_Project/BIOM5350_final_project/data/lifespan_standard_female.txt",
  header = TRUE,
  sep = "\t"
)

plink_pheno <- plink_pheno %>%
  filter(!is.na(lifespan))

matched_lifespan <- plink_pheno %>%
  semi_join(fam, by = c("FID", "IID"))

nrow(plink_pheno)       # Should be 193
nrow(matched_lifespan)  # Should be 193


write.table(
  matched_lifespan,
  file = "/home/user/P00_Final_Project/BIOM5350_final_project/data/lifespan_standard_female.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)



write.table(
  matched_lifespan %>% select(FID, IID),
  file = "/home/user/P00_Final_Project/BIOM5350_final_project/data/lifespan_samples.keep",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)






###### looking at the QC reports for the genetic data

library(tidyverse)

freq <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2_lifespan_qc.frq",
  col_types = cols(CHR = col_character()),
  show_col_types = FALSE
)

missing <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2_lifespan_qc.lmiss",
  col_types = cols(CHR = col_character()),
  show_col_types = FALSE
)
summary(freq$MAF)
summary(missing$F_MISS
        
        
        
##### exploring MAF and missingness filters
# Proportion of variants retained under different MAF thresholds
maf_summary <- tibble(
  threshold = c(0, 0.01, 0.02, 0.05, 0.10),
  variants_retained = map_int(
    threshold,
    ~ sum(freq$MAF >= .x, na.rm = TRUE)
  )
) %>%
  mutate(
    proportion_retained = variants_retained / nrow(freq)
  )

maf_summary
        
          
missing_summary <- tibble(
  threshold = c(0.01, 0.05, 0.10, 0.20),
  variants_retained = map_int(
    threshold,
    ~ sum(missing$F_MISS <= .x, na.rm = TRUE)
  )
) %>%
  mutate(
    proportion_retained = variants_retained / nrow(missing)
  )

missing_summary
        
        
        
sample_missing <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/dgrp2_lifespan_qc05_missing.imiss",
  show_col_types = FALSE
)

summary(sample_missing$F_MISS)