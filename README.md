# ERIE trial – omics analyses

Analysis code for the plasma metabolomics and faecal metagenomics analyses of the ERIE trial (high-fructose vs low-fructose diet).

## Scripts

| Script | Contents |
|---|---|
| `metabolomics_analyses.R` | Plasma metabolomics: PCA and PERMANOVA (baseline vs post-intervention within each diet), Group × Visit interaction analysis with linear mixed models (volcano plot and lipid bar plot), Spearman correlations between metabolite changes and changes in clinical variables (heatmap), and the change from baseline of the selected ceramide |
| `metagenomics analyses.R` | Faecal metagenomics (species level): Bray-Curtis PCoA and PERMANOVA (baseline vs post-intervention within each diet), Group × Time interaction analysis with linear mixed models (volcano plot), and Spearman correlations between species changes and changes in clinical variables (heatmap) |

## Input data

Run the scripts with the project folder as the working directory and place the input files in that folder.

**Source data (published with the article)**

| File | Used by | Sheets |
|---|---|---|
| `Source data Fig. 4.xlsx` | `metabolomics_analyses.R` | `randomization_data` (Subject_ID and diet group), `clinical_variables` (clinical variables at FCT1 and FCT2) |
| `Source data Fig. 5.xlsx` | `metagenomics analyses.R` | `randomization_data` (Subject_ID and diet group), `clinical_variables` (clinical variables at FCT1 and FCT2) |

**Omics data (controlled access)**

The metabolomics and metagenomics data are available under controlled access from the European Genome-phenome Archive (EGA); see the Data availability statement of the article for the accession numbers.

- Metabolomics: `Metabolomics/Metabolon.ERIE.zip` (placed in the project folder)
- Metagenomics: `ERIE_sg_abundance.rds`, `ERIE_sg_taxtable.rds` and `ERIE_sg_metadata.rds`. Set `metagenomics_dir` at the top of the data-loading section of `metagenomics analyses.R` to the folder with these files.

## Software

All analyses were performed in R (version 4.5.2).

R packages used: readxl, writexl, dplyr, tidyr, tibble, purrr, phyloseq, vegan, permute, compositions, lme4, lmerTest, broom.mixed, emmeans, gtsummary, ggplot2, cowplot, scales.

phyloseq is installed from Bioconductor:

```r
install.packages("BiocManager")
BiocManager::install("phyloseq")
```

All other packages are available from CRAN. Figures use the Arial font, which must be installed on the system.

## Contact

For questions about the code, please open an issue in this repository.
