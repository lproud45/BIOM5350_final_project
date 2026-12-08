#### Written by Luke Proud 12/8/2026
### this script runs a linear regression to assess the impact of the significant SNPs on the phenotype


library(tidyverse)

####### analysis of significant SNPs using linear regression

geno <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/top5_interaction_genotypes.raw",
  show_col_types = FALSE
)

glimpse(geno)
dim(geno)


snp_cols <- names(geno)[7:12]

#### looking at dosage
genotype_summary <- geno %>%
  select(all_of(snp_cols)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "SNP",
    values_to = "dosage"
  ) %>%
  count(SNP, dosage) %>%
  group_by(SNP) %>%
  mutate(
    proportion = n / sum(n)
  ) %>%
  ungroup()

genotype_summary
#### and coverage
geno %>%
  summarise(
    across(
      all_of(snp_cols),
      ~ sum(is.na(.x))
    )
  )


snp_ids <- c(
  "2L_8227202_SNP",
  "2L_8838929_SNP",
  "2R_11464550_SNP",
  "2R_17951677_SNP",
  "3L_9115079_SNP",
  "3L_9559963_SNP"
)

# Match each SNP ID to its full genotype column name
snp_cols <- map_chr(
  snp_ids,
  ~ {
    matches <- names(geno)[startsWith(names(geno), .x)]
    if (length(matches) != 1) stop("Could not uniquely match ", .x)
    matches
  }
)

# Create a compact modelling dataset
geno_model <- geno %>%
  transmute(
    lifespan = as.numeric(PHENOTYPE),
    G1 = .data[[snp_cols[1]]],
    G2 = .data[[snp_cols[2]]],
    G3 = .data[[snp_cols[3]]],
    G4 = .data[[snp_cols[4]]],
    G5 = .data[[snp_cols[5]]],
    G6 = .data[[snp_cols[6]]]
  ) %>%
  filter(if_all(G1:G6, ~ !is.na(.x)))

dim(geno_model)

model_main <- lm(
  lifespan ~ G1 + G2 + G3 + G4 + G5 + G6,
  data = geno_model
)

model_epistasis <- lm(
  lifespan ~ G1 + G2 + G3 + G4 + G5 + G6 +
    G2:G4 +
    G2:G6 +
    G2:G3 +
    G2:G5,
  data = geno_model
)



results <- tibble(
  model = c("Main effects", "Main effects + interactions"),
  R2 = c(
    summary(model_main)$r.squared,
    summary(model_epistasis)$r.squared
  ),
  adjusted_R2 = c(
    summary(model_main)$adj.r.squared,
    summary(model_epistasis)$adj.r.squared
  ),
  residual_SD = c(
    sigma(model_main),
    sigma(model_epistasis)
  )
)

results



partial_R2 <- (
  deviance(model_main) - deviance(model_epistasis)
) / deviance(model_main)

additional_R2 <- (
  summary(model_epistasis)$r.squared -
  summary(model_main)$r.squared
)

partial_R2
additional_R2


anova(model_main, model_epistasis)

summary(model_epistasis)