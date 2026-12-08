#### Written by Luke Proud 12/8/2026
### this file generates a the figure from the Plink outputs
### it also extracts the loci with pvalues that beat the bonferoni corrected p-value

library(tidyverse)

# Individual SNP-pair interaction results
interactions <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/epistasis_full.epi.qt",
  col_types = cols(
    CHR1 = col_character(),
    SNP1 = col_character(),
    CHR2 = col_character(),
    SNP2 = col_character()
  ),
  show_col_types = FALSE
)

# Per-SNP summary
snp_summary <- read_table(
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/epistasis_full_merged.epi.qt.summary",
  col_types = cols(
    CHR = col_character(),
    SNP = col_character(),
    BEST_CHR = col_character(),
    BEST_SNP = col_character()
  ),
  show_col_types = FALSE
)

glimpse(interactions)
dim(interactions)
head(interactions)

interactions %>%
  arrange(P) %>%
  slice_head(n = 20)

summary(interactions$P)
summary(interactions$BETA_INT)
n_distinct(interactions$SNP1)
n_distinct(interactions$SNP2)

glimpse(snp_summary)
dim(snp_summary)
head(snp_summary)

snp_summary %>%
  arrange(desc(N_SIG)) %>%
  slice_head(n = 20)

snp_summary %>%
  arrange(desc(BEST_CHISQ)) %>%
  slice_head(n = 20)


###### establishing a significance threshold 
##### given the 36476 input SNPs there could be 665231050 possible tests
n_tests <- 665231050
bonferroni_threshold <- 0.05 / n_tests

bonferroni_threshold


bonferroni_hits <- interactions %>%
  filter(P < bonferroni_threshold) %>%
  arrange(P) %>%
  select(CHR1, SNP1, CHR2, SNP2, BETA_INT, STAT, P)

bonferroni_hits
nrow(bonferroni_hits)

top20_snps <- bind_rows(
  interactions %>%
    arrange(P) %>%
    slice_head(n = 20) %>%
    transmute(CHR = CHR1, SNP = SNP1),

  interactions %>%
    arrange(P) %>%
    slice_head(n = 20) %>%
    transmute(CHR = CHR2, SNP = SNP2)
) %>%
  count(CHR, SNP, sort = TRUE)

top20_snps %>%
  slice_head(n = 15)

####################################### prep data for plotting 
best_per_snp <- bind_rows(
  interactions %>%
    transmute(
      CHR = CHR1,
      SNP = SNP1,
      partner_chr = CHR2,
      partner_snp = SNP2,
      BETA_INT,
      P
    ),

  interactions %>%
    transmute(
      CHR = CHR2,
      SNP = SNP2,
      partner_chr = CHR1,
      partner_snp = SNP1,
      BETA_INT,
      P
    )
) %>%
  group_by(CHR, SNP) %>%
  slice_min(P, n = 1, with_ties = FALSE) %>%
  ungroup()

plot_data <- best_per_snp %>%
  left_join(
    bim %>% select(CHR, SNP, BP),
    by = c("CHR", "SNP")
  ) %>%
  mutate(
    logP = -log10(P),
    CHR = factor(CHR, levels = c("2L", "2R", "3L", "3R"))
  )

n_tests <- 665231050
bonferroni_threshold <- 0.05 / n_tests

bonferroni_threshold

p_manhattan <- ggplot(
  plot_data,
  aes(x = BP, y = logP)
) +
  geom_point(
    alpha = 0.65,
    size = 0.8,
    color = "#4E79A7"
  ) +
  geom_hline(
    yintercept = -log10(bonferroni_threshold),
    color = "red",
    linewidth = 0.8
  ) +
  facet_wrap(~CHR, scales = "free_x", ncol = 1) +
  labs(
    title = "Pairwise epistatic interaction significance",
    subtitle = "Most significant reported interaction involving each SNP",
    x = "Position (bp)",
    y = expression(-log[10](P)),
    caption = "Red line: genome-wide Bonferroni threshold"
  ) +
  theme_classic() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

ggsave(p_manhattan, file = "/home/user/P00_Final_Project/BIOM5350_final_project/figures/manhattan_plot.pdf")



p_beta <- ggplot(
  plot_data,
  aes(x = BP, y = BETA_INT)
) +
  geom_hline(
    yintercept = 0,
    color = "grey40",
    linewidth = 0.5
  ) +
  geom_point(
    alpha = 0.65,
    size = 0.8,
    color = "#4E79A7"
  ) +
  facet_wrap(~CHR, scales = "free_x", ncol = 1) +
  labs(
    title = "Pairwise epistatic interaction effect sizes",
    subtitle = "BETA_INT for the most significant reported interaction involving each SNP",
    x = "Position (bp)",
    y = "Interaction coefficient (BETA_INT)"
  ) +
  theme_classic() +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

ggsave(p_beta, file = "/home/user/P00_Final_Project/BIOM5350_final_project/figures/beta_plot.pdf")


########## Exploring the top 5 SNPs

top5 <- interactions %>%
  arrange(P) %>%
  slice_head(n = 5)

top5_snps <- unique(c(top5$SNP1, top5$SNP2))

length(top5_snps)
top5_snps

write_lines(
  top5_snps,
  "/home/user/P00_Final_Project/BIOM5350_final_project/data/top5_interaction_snps.txt"
)

