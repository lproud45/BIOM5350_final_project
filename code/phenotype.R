### libraries
library(tidyverse)

#### load phenotypic data
phenotypes <- readxl::read_excel("/home/user/P00_Final_Project/BIOM5350_final_project/data/supplementary_files_nunez_2024/Table_S9_GENETICS-2023-306673.xlsx")

#### sort phenotypes by the number of phenotyped lines
sort(sapply(phenotypes[-c(1:2)], \(x) sum(!is.na(x) & trimws(x) != "NA" & trimws(x) != "")), decreasing = TRUE)

#### selected phenotype: Lifespan_standard_female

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

