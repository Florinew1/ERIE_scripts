#==================================================
# ERIE_scripts: GENERATE A SIMULATED DEMO DATASET
#
#   The trial data are under controlled access, so this script writes a small
#   SIMULATED dataset with the same structure, so that both analysis scripts
#   can be run and inspected without access to the real data.
#
#   Output (folder demo_data/, which mirrors the project folder):
#     Source data Fig. 4.xlsx            randomization_data, clinical_variables
#     Source data Fig. 5.xlsx            idem
#     Metabolomics/Metabolon.ERIE.zip    phyloseq object, as delivered
#     metagenomics/ERIE_sg_abundance.rds
#     metagenomics/ERIE_sg_taxtable.rds
#     metagenomics/ERIE_sg_metadata.rds
#
#   To run the demo:
#     setwd("demo_data")
#     metagenomics_dir <- "metagenomics"
#     source("../metabolomics_analyses.R")
#     source("../metagenomics_analyses.R")
#
#   NOTE: the values are random. They are meant to exercise the code, not to
#   resemble the trial results.
#
#   Packages: writexl, phyloseq
#==================================================
set.seed(42)

OUT          <- "demo_data"
N_PER_GROUP  <- 20
N_METABOLITES <- 60
N_SPECIES     <- 80

dir.create(file.path(OUT, "Metabolomics"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "metagenomics"), recursive = TRUE, showWarnings = FALSE)

#--------------------------------------------------
# 1. SUBJECTS AND RANDOMISATION
#--------------------------------------------------
subjects <- sprintf("ER%03d", seq_len(2 * N_PER_GROUP))
groups   <- rep(c("High-fructose diet", "Low-fructose diet"), each = N_PER_GROUP)

randomization_data <- data.frame(Subject_ID = subjects, Group = groups,
                                 stringsAsFactors = FALSE)

# Latent subject-level variable, shared by the clinical variables, a few
# metabolites and a few species. Without it the omics-clinical correlations are
# pure noise, nothing survives FDR correction, and the parts of the scripts that
# plot the significant features have nothing to draw.
u <- setNames(rnorm(length(subjects)), subjects)

#--------------------------------------------------
# 2. CLINICAL VARIABLES (wide: <var>_FCT1 and <var>_FCT2)
#    All values are positive, because the script takes log ratios.
#--------------------------------------------------
clinical_base_vars <- c("Fructose_Cmax", "UA_AUC", "CH4_AUC", "HOMA-IR",
                        "AST", "ALT", "GGT", "Triglycerides", "Fibroscan_CAP")
baseline_means <- c(120, 350, 40, 2.5, 28, 35, 40, 1.5, 260)

clinical_variables <- data.frame(Subject_ID = subjects, stringsAsFactors = FALSE)

for (i in seq_along(clinical_base_vars)) {
  v  <- clinical_base_vars[i]
  mu <- baseline_means[i]
  fct1 <- round(rlnorm(length(subjects), log(mu), 0.25), 2)
  # a modest diet effect, so the correlations have something to find
  effect <- ifelse(groups == "High-fructose diet", 0.08, -0.02)
  fct2 <- round(fct1 * exp(effect + 0.35 * u + rnorm(length(subjects), 0, 0.15)), 2)
  clinical_variables[[paste0(v, "_FCT1")]] <- fct1
  clinical_variables[[paste0(v, "_FCT2")]] <- fct2
}

# A few missing values, as in a real dataset
clinical_variables[sample(nrow(clinical_variables), 3), "GGT_FCT2"] <- NA

writexl::write_xlsx(
  list(randomization_data = randomization_data,
       clinical_variables = clinical_variables),
  file.path(OUT, "Source data Fig. 4.xlsx"))

writexl::write_xlsx(
  list(randomization_data = randomization_data,
       clinical_variables = clinical_variables),
  file.path(OUT, "Source data Fig. 5.xlsx"))

#--------------------------------------------------
# 3. METABOLOMICS: phyloseq object
#    Sub-pathways are taken from the list the lipid figure expects, so the
#    mapping check in metabolomics_analyses.R passes.
#--------------------------------------------------
LIPID_SUB_PATHWAYS <- c(
  "Long Chain Saturated Fatty Acid",
  "Long Chain Monounsaturated Fatty Acid",
  "Long Chain Polyunsaturated Fatty Acid (n3 and n6)",
  "Fatty Acid, Monohydroxy",
  "Fatty Acid, Dicarboxylate",
  "Fatty Acid Metabolism (Acyl Choline)",
  "Fatty Acid Metabolism (also BCAA Metabolism)",
  "Endocannabinoid",
  "Phosphatidylinositol (PI)",
  "Lysophospholipid",
  "Lysoplasmalogen",
  "Phospholipid Metabolism",
  "Sphingolipid Synthesis",
  "Ceramides",
  "Hexosylceramides (HCER)",
  "Sterol",
  "Pregnenolone Steroids",
  "Progestin Steroids",
  "Androgenic Steroids",
  "Primary Bile Acid Metabolism",
  "Secondary Bile Acid Metabolism")

OTHER_PATHWAYS <- data.frame(
  SUPER_PATHWAY = c("Amino Acid", "Carbohydrate", "Nucleotide", "Xenobiotics"),
  SUB_PATHWAY   = c("Glutamate Metabolism", "Fructose, Mannose and Galactose Metabolism",
                    "Purine Metabolism", "Food Component/Plant"),
  stringsAsFactors = FALSE)

n_lipid <- length(LIPID_SUB_PATHWAYS)                 # one metabolite per sub-pathway
n_other <- N_METABOLITES - n_lipid

tax_meta <- rbind(
  data.frame(SUPER_PATHWAY = "Lipid", SUB_PATHWAY = LIPID_SUB_PATHWAYS,
             stringsAsFactors = FALSE),
  OTHER_PATHWAYS[sample(nrow(OTHER_PATHWAYS), n_other, replace = TRUE), ])

tax_meta$CHEMICAL_NAME <- sprintf("demo metabolite %02d", seq_len(nrow(tax_meta)))

# TYPE: the script drops TYPE == "UNNAMED" before the interaction analysis.
# Only non-lipid features are marked unnamed, so every lipid sub-pathway the
# lipid figure expects survives the filter.
tax_meta$TYPE <- "NAMED"
non_lipid_idx <- which(tax_meta$SUPER_PATHWAY != "Lipid")
if (length(non_lipid_idx) >= 4)
  tax_meta$TYPE[sample(non_lipid_idx, 4)] <- "UNNAMED"

feature_ids <- sprintf("M%03d", seq_len(nrow(tax_meta)))

# The ceramide figure selects one feature by its Metabolon ID, so the demo
# ceramide carries that same ID and the analysis script runs unchanged.
CERAMIDE_ID <- "100015755"
i_ceramide <- which(tax_meta$SUB_PATHWAY == "Ceramides")[1]
feature_ids[i_ceramide] <- CERAMIDE_ID
tax_meta$CHEMICAL_NAME[i_ceramide] <- "demo ceramide (d18:1/24:0)"

rownames(tax_meta) <- feature_ids

# Samples: two per subject
met_samples <- data.frame(
  SampleID             = paste0(rep(subjects, each = 2), "_", c("wk0", "wk4")),
  SUBJECT_OR_ANIMAL_ID = rep(subjects, each = 2),
  CLIENT_SAMPLE_ID     = paste0(rep(subjects, each = 2), "_", c("wk0", "wk4")),
  TIME_POINT           = rep(c("wk0", "wk4"), times = length(subjects)),
  stringsAsFactors = FALSE)
rownames(met_samples) <- met_samples$SampleID

met_group <- randomization_data$Group[match(met_samples$SUBJECT_OR_ANIMAL_ID,
                                            randomization_data$Subject_ID)]

# Abundances: lognormal, with a true Group x Visit effect in the first 8 features
otu <- matrix(NA_real_, nrow = nrow(tax_meta), ncol = nrow(met_samples),
              dimnames = list(feature_ids, met_samples$SampleID))

subject_effect <- setNames(rnorm(length(subjects), 0, 0.3), subjects)

is_wk4 <- met_samples$TIME_POINT == "wk4"

for (i in seq_len(nrow(tax_meta))) {
  base     <- rnorm(1, 15, 1.5)
  int      <- if (i <= 8) 0.8 else 0        # interaction size on the log2 scale
  coupling <- if (i <= 8) 1.2 else 0        # link with the clinical variables
  mu <- base +
    subject_effect[met_samples$SUBJECT_OR_ANIMAL_ID] +
    int * (met_group == "High-fructose diet" & is_wk4) +
    coupling * u[met_samples$SUBJECT_OR_ANIMAL_ID] * is_wk4
  otu[i, ] <- 2^(mu + rnorm(nrow(met_samples), 0, 0.4))
}

# A few true zeros, which the script imputes with half the minimum
otu[sample(length(otu), round(0.01 * length(otu)))] <- 0

ERIE_metabolomics_ps <- phyloseq::phyloseq(
  phyloseq::otu_table(otu, taxa_are_rows = TRUE),
  phyloseq::tax_table(as.matrix(tax_meta)),
  phyloseq::sample_data(met_samples))

met_dir <- file.path(OUT, "Metabolomics", "Metabolon.ERIE")
dir.create(met_dir, showWarnings = FALSE)
saveRDS(ERIE_metabolomics_ps, file.path(met_dir, "Metabolon.ps.ERIE.B.RDS"))

# Zip it the way the analysis script expects: the RDS at the root of the archive.
#
# The analysis script unzips this archive OVER the folder, so a stale zip would
# overwrite the file just written and the old annotation would come back.
# The old archive is therefore removed first, and a failure stops the script.
zip_path <- file.path(OUT, "Metabolomics", "Metabolon.ERIE.zip")
if (file.exists(zip_path)) file.remove(zip_path)

zip_ok <- FALSE

# Preferred: the zip package, which needs no external zip program (Windows too)
if (requireNamespace("zip", quietly = TRUE)) {
  zip_ok <- tryCatch({
    zip::zip(zipfile = normalizePath(zip_path, mustWork = FALSE),
             files   = "Metabolon.ps.ERIE.B.RDS",
             root    = met_dir)
    TRUE
  }, error = function(e) FALSE)
}

# Fallback: utils::zip, which calls an external zip program
if (!zip_ok) {
  old_wd <- setwd(met_dir)
  zip_ok <- tryCatch({
    status <- utils::zip(zipfile = "../Metabolon.ERIE.zip",
                         files = "Metabolon.ps.ERIE.B.RDS")
    identical(as.integer(status), 0L)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  setwd(old_wd)
}

if (!zip_ok || !file.exists(zip_path)) {
  stop("Could not create ", zip_path, ".\n",
       "Install the zip package (install.packages(\"zip\")) and run this script ",
       "again, or zip ", file.path(met_dir, "Metabolon.ps.ERIE.B.RDS"),
       " by hand so that the RDS sits at the root of the archive.\n",
       "Do not leave an older archive in place: the analysis script unzips it ",
       "over the folder and would restore the old file.")
}

cat("Metabolomics archive written:", zip_path, "\n")
print(utils::unzip(zip_path, list = TRUE))

#--------------------------------------------------
# 4. METAGENOMICS: abundance, taxonomy, metadata
#    Sample identifiers carry the trailing _NB that the script strips.
#--------------------------------------------------
mg_sample_ids <- paste0(rep(subjects, each = 2), "_", c("WK0", "WK4"), "_NB")

species <- sprintf("Demobacter species%02d", seq_len(N_SPECIES))
genera  <- sprintf("Demobacter%02d", ceiling(seq_len(N_SPECIES) / 4))
families <- sprintf("Demobacteraceae%02d", ceiling(seq_len(N_SPECIES) / 10))

mg_group <- rep(groups, each = 2)
mg_time  <- rep(c("WK0", "WK4"), times = length(subjects))

counts <- matrix(rlnorm(length(mg_sample_ids) * N_SPECIES, 2, 1.2),
                 nrow = length(mg_sample_ids), ncol = N_SPECIES,
                 dimnames = list(mg_sample_ids, species))

# A true Group x Time effect in the first 5 species, and a link with the
# clinical variables through u, so some correlations survive FDR correction
mg_subject <- rep(subjects, each = 2)

for (j in 1:5) {
  bump <- ifelse(mg_group == "High-fructose diet" & mg_time == "WK4", 2.5, 1) *
    ifelse(mg_time == "WK4", exp(0.9 * u[mg_subject]), 1)
  counts[, j] <- counts[, j] * bump
}

# Sparsity, then relative abundance per sample
counts[sample(length(counts), round(0.25 * length(counts)))] <- 0
ERIE_sg_abundance <- counts / rowSums(counts)

ERIE_sg_taxtable <- data.frame(
  Kingdom = "Bacteria",
  Phylum  = "Demobacteriota",
  Class   = "Demobacteria",
  Order   = "Demobacterales",
  Family  = families,
  Genus   = genera,
  Species = species,
  row.names = species,
  stringsAsFactors = FALSE)

ERIE_sg_metadata <- data.frame(
  SampleID  = mg_sample_ids,
  ID        = rep(subjects, each = 2),
  Timepoint = mg_time,
  row.names = mg_sample_ids,
  stringsAsFactors = FALSE)

saveRDS(ERIE_sg_abundance, file.path(OUT, "metagenomics", "ERIE_sg_abundance.rds"))
saveRDS(ERIE_sg_taxtable,  file.path(OUT, "metagenomics", "ERIE_sg_taxtable.rds"))
saveRDS(ERIE_sg_metadata,  file.path(OUT, "metagenomics", "ERIE_sg_metadata.rds"))

#--------------------------------------------------
# 5. CHECK: is the omics-clinical link strong enough?
#    The analysis scripts select features whose change correlates with a
#    clinical change at FDR < 0.05. If nothing survives, those selections are
#    empty and the plotting code downstream has nothing to draw.
#--------------------------------------------------
clin_delta <- log(clinical_variables$Fructose_Cmax_FCT2) -
  log(clinical_variables$Fructose_Cmax_FCT1)

# Species 1: change in log10 relative abundance, WK0 -> WK4
sp1_wk0 <- ERIE_sg_abundance[seq(1, nrow(ERIE_sg_abundance), by = 2), 1]
sp1_wk4 <- ERIE_sg_abundance[seq(2, nrow(ERIE_sg_abundance), by = 2), 1]
sp1_delta <- log10(sp1_wk4 + 1e-6) - log10(sp1_wk0 + 1e-6)

# Metabolite 1: change in log2 abundance
m1_wk0 <- otu[1, met_samples$TIME_POINT == "wk0"]
m1_wk4 <- otu[1, met_samples$TIME_POINT == "wk4"]
m1_delta <- log2(m1_wk4) - log2(m1_wk0)

check <- function(x, y, what) {
  ok <- !is.na(x) & !is.na(y) & is.finite(x) & is.finite(y)
  tst <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  cat(sprintf("%-28s rho = %5.2f, P = %.1e, n = %d\n",
              what, tst$estimate, tst$p.value, sum(ok)))
  invisible(tst$p.value)
}

cat("\nCheck: correlation with the change in Fructose_Cmax\n")
p_sp  <- check(sp1_delta, clin_delta, "species 1 (of 5 coupled)")
p_met <- check(m1_delta,  clin_delta, "metabolite 1 (of 8 coupled)")

if (p_sp > 1e-3 || p_met > 1e-3) {
  warning("The coupling came out weak in this draw. Increase the coefficients ",
          "0.35 (clinical), 1.2 (metabolites) and 0.9 (species), or raise ",
          "N_PER_GROUP, and run this script again.")
}

cat("\nSimulated demo data written to", normalizePath(OUT), "\n")
cat("Subjects:", length(subjects), "| metabolites:", nrow(tax_meta),
    "| species:", N_SPECIES, "\n")

#==================================================
# HOW TO RUN THE ANALYSIS SCRIPTS ON THE DEMO DATA
#
#   The scripts use relative paths, so everything is decided by the working
#   directory: set it to demo_data/ and the same lines read the simulated files.
#   The real data sit one level up and are not touched.
#
#   Start from a clean session (RStudio: Session > Restart R), then:
#
#     project_dir <- "path/to/ERIE_scripts"    # folder with the two .R scripts
#
#     setwd(file.path(project_dir, "demo_data"))
#     metagenomics_dir <- "metagenomics"       # the script leaves this unset
#
#     source(file.path(project_dir, "metabolomics_analyses.R"))
#     source(file.path(project_dir, "metagenomics analyses.R"))
#
#     setwd(project_dir)                       # back to the real project folder
#
#   Forgetting the last line means the next real run writes its output into
#   demo_data/.
#==================================================
cat("\nTo run the analysis scripts on these data:\n",
    '  setwd("demo_data"); metagenomics_dir <- "metagenomics"\n',
    '  source("../metabolomics_analyses.R")\n',
    '  source("../metagenomics analyses.R")\n',
    "  setwd(\"..\")\n", sep = "")