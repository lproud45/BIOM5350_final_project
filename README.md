# BIOM5350_final_project
This github is for my BIOM 5350 final project

The goal of this project is to run an epistatis GWAS on drosophila phenotypic data to determine if epistatic interactions between loci impact the lifespan of Drosophila in a common garden.

The AI_use_disclosure document states that I used Chat GPT-6 to develop the code for this project

/chat_history holds the prompt and chat history from GPT-6 used to develop the code base as well as the development plan document I created at the start of the project

/data is where the data for the project lives (I could not save the data to github becasue the files were too large)

/software holds a copy of the Plink software (downloaded in code/make_genotype_input.sh)

/code holds the code base necessary to replicate the analysis

- phenotype.R loads the supplemental table from nunez et al. 2024 and includes the code I used to select female lifespan as the focal trait of this anlysis and code to write that phenotypic data into the proper format for Plink 1.9
- prep_inputs.R was used to determine which genotypes had both genetic and phenotypic data and has other roles in filtering the genetic data by Minor alllele frequency and missingness
- make_genotype_input.sh downloads PLINK, reads the VCF and converts it into the format for Plink. Then it runs the epistasis scan using plink 1.9
- make_figure.R reads the Plink output files and generates the figures
- linear_regression.R runs a linear regression model with the interactions determinesd to be significant in make_figure.R, uses the genotype matrix built at the bottom of make_genotype_input.

