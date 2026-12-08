#### Written by Luke Proud 12/8/2026
#### this script opens supplemental table 9 from Nunez et al 2024 (https://doi-org.proxy.library.upenn.edu/10.1093/genetics/iyad207)
#### I then select a phenotype from the table and write it into the format used by Plink 1.9

### libraries
library(tidyverse)

#### load phenotypic data
phenotypes <- readxl::read_excel("/home/user/P00_Final_Project/BIOM5350_final_project/data/supplementary_files_nunez_2024/Table_S9_GENETICS-2023-306673.xlsx")

#### sort phenotypes by the number of phenotyped lines
sort(sapply(phenotypes[-c(1:2)], \(x) sum(!is.na(x) & trimws(x) != "NA" & trimws(x) != "")), decreasing = TRUE)

#### selected phenotype: Lifespan_standard_female
#### this phenotype was selected because it had most of the gentypes measured, is fitness related, and the original GWAS (PMID: 25922346) found no significant SNPs

#### make phenotype table
lifespan_data <- phenotypes %>%
  transmute(
    ral_id,
    lifespan = as.numeric(na_if(trimws(Lifespan_standard_female), "NA"))
  ) %>% mutate(sample_ID = paste0("line_", ral_id))

#### sneak peek at the data
sum(!is.na(lifespan_data$lifespan))
summary(lifespan_data$lifespan)

#### remove NA's
lifespan_data <- lifespan_data %>%
  filter(!is.na(lifespan))

dim(lifespan_data)

plink_pheno <- lifespan_data %>%
  mutate(
    FID = sample_ID,
    IID = sample_ID,
    lifespan = ifelse(is.na(lifespan), -9, lifespan)
  ) %>%
  select(FID, IID, lifespan)

write.table(
  plink_pheno,
  file = "/home/user/P00_Final_Project/BIOM5350_final_project/data/lifespan_standard_female.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

