# ERIE trial – omics analyses

Analysis code for the plasma metabolomics and faecal metagenomics analyses of the ERIE trial (high-fructose vs low-fructose diet).

## Contents

```
metabolomics_analyses.R      plasma metabolomics
metagenomics_analyses.R      faecal metagenomics
make_demo_data.R             generates the simulated demo dataset
demo_data/                   simulated dataset, so the scripts can be run
```

| Script | Contents |
|---|---|
| `metabolomics_analyses.R` | Plasma metabolomics: PCA and PERMANOVA (baseline vs post-intervention within each diet), Group × Visit interaction analysis with linear mixed models (volcano plot and lipid bar plot), Spearman correlations between metabolite changes and changes in clinical variables (heatmap), and the change from baseline of the selected ceramide |
| `metagenomics_analyses.R` | Faecal metagenomics (species level): Bray-Curtis PCoA and PERMANOVA (baseline vs post-intervention within each diet), Group × Visit interaction analysis with linear mixed models (volcano plot), and Spearman correlations between species changes and changes in clinical variables (heatmap) |

---

## 1. System requirements

### Software dependencies

All analyses were performed in R (version 4.5.2) with the following packages.

| Package | Version |
|---|---|
| readxl | 1.5.0 |
| writexl | 2.0.1 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| tibble | 3.3.1 |
| purrr | 1.2.2 |
| phyloseq | 1.54.2 |
| vegan | 2.7.5 |
| permute | 0.9.10 |
| lme4 | 2.0.6 |
| lmerTest | 3.2.1 |
| broom.mixed | 0.2.9.7 |
| emmeans | 2.0.4 |
| ggplot2 | 4.0.3 |
| cowplot | 1.2.0 |
| scales | 1.4.0 |

Figures use the Arial font, which must be installed on the system.

### Operating systems tested on

- Windows 11 x64 (build 26200), platform `x86_64-w64-mingw32`, R 4.5.2

### Non-standard hardware

None. All analyses run on a standard desktop or laptop computer. No GPU, cluster or other specialised hardware is required.

---

## 2. Installation guide

### Instructions

```r
# CRAN packages
install.packages(c("readxl", "writexl", "dplyr", "tidyr", "tibble", "purrr",
                   "vegan", "permute", "lme4", "lmerTest", "broom.mixed",
                   "emmeans", "ggplot2", "cowplot", "scales"))

# Bioconductor
install.packages("BiocManager")
BiocManager::install("phyloseq")
```

Then download or clone this repository.

### Typical install time

Approximately 5–10 minutes on a normal desktop computer using precompiled packages (Windows, macOS). On Linux, where packages are compiled from source, installation takes longer.

---

## 3. Demo

The metabolomics and metagenomics data of the trial are under controlled access (see section 4), so this repository contains a small **simulated** dataset in `demo_data/` with the same structure as the real input files. It allows the code to be run and inspected without access to the trial data. The dataset was generated with `make_demo_data.R`; all values are random and do not resemble the results of the trial.

### Instructions to run on the demo data

The scripts use paths relative to the working directory, so running the demo is a matter of pointing the working directory at `demo_data/`. Start from a clean R session.

```r
project_dir <- "path/to/ERIE_scripts"      # folder containing the two scripts

setwd(file.path(project_dir, "demo_data"))
metagenomics_dir <- "metagenomics"

source(file.path(project_dir, "metabolomics_analyses.R"))
source(file.path(project_dir, "metagenomics_analyses.R"))

setwd(project_dir)
```

To regenerate the demo dataset, run `make_demo_data.R` with the project folder as the working directory. That script additionally requires the `zip` package (`install.packages("zip")`); the analysis scripts themselves do not.

### Expected output

Console output with the PERMANOVA results, the linear mixed model estimates for the Group × Visit interaction, and the Spearman correlations between the omics changes and the changes in the clinical variables, followed by the corresponding figures: the PCA and PCoA plots, the volcano plots, the lipid bar plot, the correlation heatmaps and the per-feature change-from-baseline panels.

Because the demo data are simulated, the values differ from those in the article; the structure of the output is identical.

### Expected run time

Under 5 minutes on a normal desktop computer.

---

## 4. Instructions for use

### Input data of the article

Run the scripts with the project folder as the working directory and place the input files in that folder.

**Source data (published with the article)**

| File | Used by | Sheets |
|---|---|---|
| `Source data Fig. 4.xlsx` | `metabolomics_analyses.R` | `randomization_data` (Subject_ID and diet group), `clinical_variables` (clinical variables at FCT1 and FCT2) |
| `Source data Fig. 5.xlsx` | `metagenomics_analyses.R` | `randomization_data`, `clinical_variables` |

**Omics data (controlled access)**

The metabolomics and metagenomics data are available under controlled access from the European Genome-phenome Archive (EGA); see the Data availability statement of the article for the accession numbers.

- Metabolomics: `Metabolomics/Metabolon.ERIE.zip` (placed in the project folder)
- Metagenomics: `ERIE_sg_abundance.rds`, `ERIE_sg_taxtable.rds` and `ERIE_sg_metadata.rds`. Set `metagenomics_dir` at the top of the data-loading section of `metagenomics_analyses.R` to the folder with these files.

### How to run the scripts on your own data

The scripts expect input with the following structure; `make_demo_data.R` shows how each object is built.

| Object | Structure |
|---|---|
| `randomization_data` | One row per subject: `Subject_ID`, `Group` (`High-fructose diet` / `Low-fructose diet`) |
| `clinical_variables` | One row per subject: `Subject_ID` and, per clinical variable, a `<variable>_FCT1` and a `<variable>_FCT2` column. The variables used are listed in `outcome_vars_delta` in `metabolomics_analyses.R` |
| Metabolomics | A phyloseq object. Sample data: `SUBJECT_OR_ANIMAL_ID`, `CLIENT_SAMPLE_ID`, `TIME_POINT` (`wk0` / `wk4`). Taxonomy table: `CHEMICAL_NAME`, `SUPER_PATHWAY`, `SUB_PATHWAY`, `TYPE` (`NAMED` / `UNNAMED`) |
| Metagenomics | `ERIE_sg_abundance.rds`: samples × species relative abundance matrix. `ERIE_sg_taxtable.rds`: taxonomy with `Family`, `Genus`, `Species`. `ERIE_sg_metadata.rds`: `SampleID`, `ID`, `Timepoint` (`WK0` / `WK4`; renamed to `Visit` in the script) |

Thresholds and other settings are defined as named constants at the top of each analysis section.

### (Optional) Reproduction instructions

With access to the source data and to the EGA data, running the two scripts with the project folder as the working directory reproduces the quantitative results reported in the article.

| Script | Article item |
|---|---|
| `metabolomics_analyses.R` | Figure 4 and the corresponding supplementary figures and tables |
| `metagenomics_analyses.R` | Figure 5 and the corresponding supplementary figures and tables |

---

## License

MIT — see `LICENSE`.
