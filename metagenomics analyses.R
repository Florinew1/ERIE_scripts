# ERIE 
# set working directory
#setwd("path/to/your/folder")   # <-- change this
#getwd()                        

#Library
library(readxl)
library(dplyr)
library(gtsummary)
library(ggplot2)
library(vegan)

# Load randomization data (Subject_ID and Group)
ERIE_metadata <- as.data.frame(
  readxl::read_excel(
    "Source data Fig. 5.xlsx",
    sheet = "randomization_data"
  )
)

#==================================================
# Publication theme
#==================================================
theme_publication <- function(base_size = 6,
                              base_family = "Arial",
                              legend = "bottom",
                              line_width = 0.3) {
  
  theme_classic(
    base_family = base_family,
    base_size = base_size
  ) +
    theme(
      
      # Legend
      legend.position = legend,
      legend.title = element_blank(),
      legend.text = element_text(size = base_size, colour = "black"),
      legend.key.width  = unit(9, "pt"),
      legend.key.height = unit(5, "pt"),
      legend.spacing.x  = unit(3, "pt"),
      legend.spacing.y = unit(2, "pt"),
      legend.margin = margin(t = 0, unit = "pt"),
      legend.box.margin = margin(0, 0, 0, 0),
      
      # Panel title: bold, centred
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 6,
        colour = "black",
        margin = margin(b = 2, unit = "pt")
      ),
      
      # Caption: small, left-aligned, wraps under the panel
      plot.caption = element_text(
        hjust = 0,
        size = 5,
        colour = "black"
      ),
      
      # Axis titles
      axis.title.y = element_text(
        size = base_size, colour = "black",
        margin = margin(r = 4, unit = "pt")
      ),
      axis.title.x = element_text(size = base_size, colour = "black"),
      
      # Axis text
      axis.text.x = element_text(size = 5, colour = "black"),
      axis.text.y = element_text(size = 5, colour = "black"),
      
      # Axes and ticks
      axis.line = element_line(linewidth = line_width, colour = "black"),
      axis.ticks = element_line(linewidth = line_width, colour = "black"),
      axis.ticks.length = unit(1.5, "pt"),
      
      # Strip (for facets, if used)
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, colour = "black", face = "bold"),
      
      # Margins
      plot.margin = margin(t = 2, r = 2, b = 2, l = 2, unit = "pt")
    )
}

# ============================================================
# Load ERIE metagenomics data
#
# The metagenomics data are available under controlled access
# from the European Genome-phenome Archive (EGA); see the Data
# availability statement for the accession number.
# Set metagenomics_dir to the folder with the downloaded files.
# ============================================================
# metagenomics_dir <- "path/to/EGA/metagenomics"

# Check files
list.files(
  metagenomics_dir,
  full.names = TRUE
)

# Single-gene abundance
ERIE_sg_abundance <- readRDS(
  file.path(
    metagenomics_dir,
    "ERIE_sg_abundance.rds"
  )
)

# Taxonomy table
ERIE_sg_taxtable <- readRDS(
  file.path(
    metagenomics_dir,
    "ERIE_sg_taxtable.rds"
  )
)

# Sample metadata
ERIE_sg_sampledata <- readRDS(
  file.path(
    metagenomics_dir,
    "ERIE_sg_metadata.rds"
  )
)

# ============================================================
# Clean ERIE sample identifiers
# Remove trailing "_NB" from rownames and SampleID
# ============================================================
# ERIE_sg_abundance
rownames(ERIE_sg_abundance) <- sub(
  "_NB$",
  "",
  rownames(ERIE_sg_abundance)
)

# ERIE_sg_sampledata
rownames(ERIE_sg_sampledata) <- sub(
  "_NB$",
  "",
  rownames(ERIE_sg_sampledata)
)

ERIE_sg_sampledata$SampleID <- sub(
  "_NB$",
  "",
  ERIE_sg_sampledata$SampleID
)

# ============================================================
# Rename columns in ERIE_sg_sampledata
# ============================================================

ERIE_sg_sampledata <- ERIE_sg_sampledata %>%
  dplyr::rename(
    Subject_ID = ID,
    Sample_ID = SampleID
  )

# ============================================================
# Add Group to ERIE_sg_sampledata
# ============================================================

ERIE_sg_sampledata <- ERIE_sg_sampledata %>%
  dplyr::left_join(
    ERIE_metadata %>%
      dplyr::select(Subject_ID, Group) %>%
      dplyr::distinct(Subject_ID, .keep_all = TRUE),
    by = "Subject_ID"
  )

# ============================================================
# ERIE MICROBIOME
# PRIMARY ANALYSIS: DIET (within-diet only)
#
# Species relative abundance (shotgun metagenomics)
# Bray-Curtis PCoA + PERMANOVA
#
# Baseline (WK0) vs post-intervention (WK4), tested separately
# within the high- and low-fructose diet groups.
# ============================================================

set.seed(42)

# ============================================================
# 1. PREPARE SAMPLE DATA
# ============================================================

ERIE_sg_sampledata <- ERIE_sg_sampledata %>%
  dplyr::mutate(
    Sample_ID  = as.character(Sample_ID),
    Subject_ID = as.character(Subject_ID),
    
    Timepoint = factor(Timepoint, levels = c("WK0", "WK4")),
    
    Group = factor(
      Group,
      levels = c("High-fructose diet", "Low-fructose diet")
    ),
    
    # Display labels for figures only
    Timepoint_label = factor(
      Timepoint,
      levels = c("WK0", "WK4"),
      labels = c("Baseline", "Post-intervention")
    )
  )

# ============================================================
# 2. MATCH SAMPLE DATA TO ABUNDANCE DATA
# ============================================================

ERIE_sg_sampledata <- ERIE_sg_sampledata %>%
  dplyr::filter(Sample_ID %in% rownames(ERIE_sg_abundance))

ERIE_sg_abundance <- ERIE_sg_abundance[
  ERIE_sg_sampledata$Sample_ID, , drop = FALSE
]

stopifnot(rownames(ERIE_sg_abundance) == ERIE_sg_sampledata$Sample_ID)

# ============================================================
# 3. BRAY-CURTIS DISTANCE + PCoA
# (all samples, so both diet panels share the same ordination)
# ============================================================

bray_dist <- vegan::vegdist(ERIE_sg_abundance, method = "bray")

pcoa <- cmdscale(bray_dist, k = 2, eig = TRUE)

# Percentage variance explained
pcoa_var <- pcoa$eig / sum(pcoa$eig[pcoa$eig > 0])

pcoa_plotdata <- data.frame(
  Sample_ID = rownames(pcoa$points),
  PCoA1     = pcoa$points[, 1],
  PCoA2     = pcoa$points[, 2]
) %>%
  dplyr::left_join(ERIE_sg_sampledata, by = "Sample_ID")

# ============================================================
# 4. WITHIN-DIET PERMANOVA + DISPERSION (helper)
# ============================================================

run_within_diet <- function(diet) {
  
  meta <- ERIE_sg_sampledata %>%
    dplyr::filter(
      Group == diet,
      Timepoint %in% c("WK0", "WK4"),
      !is.na(Subject_ID),
      !is.na(Sample_ID)
    )
  
  # Paired subjects only (both WK0 and WK4)
  paired <- meta %>%
    dplyr::count(Subject_ID) %>%
    dplyr::filter(n == 2) %>%
    dplyr::pull(Subject_ID)
  
  meta <- meta %>%
    dplyr::filter(Subject_ID %in% paired) %>%
    dplyr::mutate(Subject_ID = factor(Subject_ID))
  
  abund <- ERIE_sg_abundance[meta$Sample_ID, , drop = FALSE]
  bray  <- vegan::vegdist(abund, method = "bray")
  
  # Permute timepoint labels within subject
  perm <- permute::how(nperm = 999, blocks = meta$Subject_ID)
  
  set.seed(42)
  permanova <- vegan::adonis2(
    bray ~ Subject_ID + Timepoint,
    data = meta,
    permutations = perm,
    by = "margin"
  )
  
  time_row <- which(rownames(permanova) == "Timepoint")
  
  stat_label <- sprintf(
    "PERMANOVA\nR² = %.3f\nP = %.3g",
    permanova$R2[time_row],
    permanova$`Pr(>F)`[time_row]
  )
  
  # Dispersion: WK0 vs WK4
  disp <- vegan::betadisper(bray, group = meta$Timepoint, type = "centroid")
  
  set.seed(42)
  disp_test <- vegan::permutest(
    disp,
    permutations = permute::how(nperm = 999, blocks = meta$Subject_ID)
  )
  
  cat("\n==============================\n", diet, "\n==============================\n")
  print(permanova)
  print(disp_test)
  
  list(
    metadata   = meta,
    permanova  = permanova,
    disp_test  = disp_test,
    stat_label = stat_label
  )
}

# ============================================================
# 5. RUN: HIGH- AND LOW-FRUCTOSE DIET (BASELINE VS POST)
# ============================================================

res_high <- run_within_diet("High-fructose diet")
res_low  <- run_within_diet("Low-fructose diet")

# ============================================================
# 6. PCoA PLOTS
# n (participants) in the title; shared axes, ellipses fully visible
# ============================================================

PCOA_TITLE_PREFIX <- "Faecal microbiota"

PCOA_COLOURS_LOW <- c(
  "Baseline"          = "#EF8274",
  "Post-intervention" = "#873027"
)

PCOA_COLOURS_HIGH <- c(
  "Baseline"          = "#77AECD",
  "Post-intervention" = "#224B63"
)

make_pcoa_plot <- function(data, diet, stat_label, colours,
                           xlim = NULL, ylim = NULL,
                           title_prefix = PCOA_TITLE_PREFIX) {
  
  n_subj <- dplyr::n_distinct(data$Subject_ID)
  
  # One-line title, e.g. "Faecal microbiome: LFrD (n = 17)"
  plot_title <- paste0(
    if (!is.null(title_prefix)) paste0(title_prefix, ": ") else "",
    diet, " (n = ", n_subj, ")"
  )
  
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = PCoA1, y = PCoA2, colour = Timepoint_label)
  ) +
    ggplot2::geom_point(size = 1.2, stroke = 0.2, alpha = 0.8) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = Timepoint_label),
      linewidth = 0.3
    ) +
    ggplot2::annotate(
      "label",
      x = Inf, y = Inf,
      label = stat_label,
      hjust = 1.05, vjust = 1.1,
      size = 5 / .pt,
      family = "Arial",
      fill = "white",
      label.size = 0.2,
      label.padding = grid::unit(1.5, "pt"),
      lineheight = 0.9
    ) +
    ggplot2::scale_colour_manual(
      values = colours,
      breaks = c("Baseline", "Post-intervention"),
      drop = FALSE
    ) +
    ggplot2::coord_cartesian(
      xlim = xlim,
      ylim = ylim,
      expand = is.null(xlim) && is.null(ylim)
    ) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 1.2, alpha = 1, linewidth = 0.3))) +
    ggplot2::labs(
      title = plot_title,
      x = paste0("PCoA1 (", round(100 * pcoa_var[1], 1), "%)"),
      y = paste0("PCoA2 (", round(100 * pcoa_var[2], 1), "%)"),
      colour = NULL
    ) +
    theme_publication(legend = "top")
}

# Helper: extract plot axis ranges (incl. ellipses)
panel_ranges <- function(p) {
  pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  list(x = pp$x.range, y = pp$y.range)
}

# Paired subjects only, as in the PERMANOVA
pcoa_high <- pcoa_plotdata %>%
  dplyr::filter(Sample_ID %in% res_high$metadata$Sample_ID)

pcoa_low <- pcoa_plotdata %>%
  dplyr::filter(Sample_ID %in% res_low$metadata$Sample_ID)

# Shared axis limits
r_high <- panel_ranges(make_pcoa_plot(
  pcoa_high, "HFrD", res_high$stat_label, PCOA_COLOURS_HIGH
))
r_low <- panel_ranges(make_pcoa_plot(
  pcoa_low, "LFrD", res_low$stat_label, PCOA_COLOURS_LOW
))

shared_xlim <- range(c(r_high$x, r_low$x))

shared_ylim <- range(c(r_high$y, r_low$y))

# Final plots (short diet labels; define HFrD/LFrD in the figure legend)
p_high <- make_pcoa_plot(
  pcoa_high, "HFrD", res_high$stat_label, PCOA_COLOURS_HIGH,
  xlim = shared_xlim, ylim = shared_ylim
)

p_low <- make_pcoa_plot(
  pcoa_low, "LFrD", res_low$stat_label, PCOA_COLOURS_LOW,
  xlim = shared_xlim, ylim = shared_ylim
)

# Display plots (low first, as in the other figures)
p_low
p_high

#================================================================================
# MICROBIOME (SPECIES): GROUP x TIMEPOINT INTERACTION - LMM (lmerTest)
# Transformation: log10 relative abundance 
#
# Model, per species:
#   transformed abundance ~ Group * Timepoint + (1 | Subject_ID)
# Group x Timepoint interaction.

#================================================================================

library(tidyr)
library(tibble)
library(compositions)
library(lme4)
library(lmerTest)
library(broom.mixed)

# Transformation used in the LMM (and in the delta correlations):
TRANSFORM <- "log10"

#================================================================================
# 1. CREATE METADATA
#================================================================================

metadata_group_time <- ERIE_sg_sampledata %>%
  dplyr::filter(
    !is.na(Group),
    !is.na(Timepoint),
    !is.na(Subject_ID)
  ) %>%
  dplyr::mutate(
    Group = factor(
      Group,
      levels = c("Low-fructose diet", "High-fructose diet")
    ),
    Timepoint  = factor(Timepoint, levels = c("WK0", "WK4")),
    Subject_ID = factor(Subject_ID)
  )

#================================================================================
# 2. KEEP SUBJECTS WITH BOTH TIMEPOINTS
#================================================================================

paired_subjects <- metadata_group_time %>%
  dplyr::count(Subject_ID) %>%
  dplyr::filter(n == 2) %>%
  dplyr::pull(Subject_ID)

metadata_group_time <- metadata_group_time %>%
  dplyr::filter(Subject_ID %in% paired_subjects)

cat("STEP 2 - Paired participants:", length(paired_subjects),
    "| samples:", nrow(metadata_group_time), "\n")

#================================================================================
# 3. CREATE ABUNDANCE MATRIX AND ALIGN SAMPLES
#================================================================================

abundance_group_time <- as.matrix(ERIE_sg_abundance[
  metadata_group_time$Sample_ID,
  ,
  drop = FALSE
])

metadata_group_time <- metadata_group_time[
  match(rownames(abundance_group_time), metadata_group_time$Sample_ID),
  ,
  drop = FALSE
]

rownames(metadata_group_time) <- metadata_group_time$Sample_ID

stopifnot(identical(rownames(abundance_group_time), rownames(metadata_group_time)))

#================================================================================
# 4. PREVALENCE + ABUNDANCE FILTER
#    Present (> 0) in >= 20 % of samples AND mean relative abundance >= 0.05 %
#    (chosen to restrict testing to ~100-150 well-measured species)
#================================================================================

MIN_PREVALENCE     <- 0.20   # present (> 0) in >= 20 % of samples
MIN_MEAN_ABUNDANCE <- 5e-4   # mean relative abundance >= 0.05 %

rel_abund <- abundance_group_time / rowSums(abundance_group_time, na.rm = TRUE)

prevalence     <- colMeans(abundance_group_time > 0, na.rm = TRUE)
mean_abundance <- colMeans(rel_abund, na.rm = TRUE)

keep_features <- names(prevalence)[
  prevalence >= MIN_PREVALENCE &
    mean_abundance >= MIN_MEAN_ABUNDANCE
]

cat(
  "STEP 4 - Kept:", length(keep_features), "of", ncol(abundance_group_time),
  "species | of which named (no GGB):", sum(!grepl("^GGB", keep_features)), "\n"
)

group_time_abundance_filt <- abundance_group_time[
  ,
  keep_features,
  drop = FALSE
]

#================================================================================
# 5. LOG10 RELATIVE ABUNDANCE
#    Relative abundance of the whole sample (rel_abund, rows sum to 1),
#    filtered species only. Zeros are replaced by half the smallest non-zero
#    value of each species (per-feature pseudocount), so species with small
#    values are not distorted by a pseudocount sized for other species.
#================================================================================

group_time_rel_filt <- rel_abund[, keep_features, drop = FALSE]

for (feat in colnames(group_time_rel_filt)) {
  x  <- group_time_rel_filt[, feat]
  pc <- min(x[x > 0], na.rm = TRUE) / 2
  group_time_rel_filt[x == 0, feat] <- pc
}

# Matrix used in the LMM and in the delta correlations
group_time_model <- log10(group_time_rel_filt)

transform_label <- "log10 relative abundance"

#================================================================================
# 6. TAXONOMY + EXCLUDE UNNAMED SPECIES
#
# Feature name: species if classified, otherwise genus, otherwise row name.
#
# Unnamed species (Feature or Species starts with "GGB") are excluded
# BEFORE the analysis, so the FDR correction only counts named species.
# The log10 values were computed on all features (full composition); only
# the testing is restricted to named species.
#================================================================================

is_classified <- function(x) {
  !is.na(x) & x != "" & x != "NA" & x != "Unclassified"
}

tax_df <- ERIE_sg_taxtable %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Taxon_rowname") %>%
  dplyr::mutate(
    Family  = as.character(Family),
    Genus   = as.character(Genus),
    Species = as.character(Species),
    Feature = dplyr::case_when(
      is_classified(Species) ~ Species,
      is_classified(Genus)   ~ Genus,
      TRUE                   ~ Taxon_rowname
    )
  ) %>%
  dplyr::select(Feature, Family, Genus, Species) %>%
  dplyr::distinct(Feature, .keep_all = TRUE)

# Unnamed species: Feature or Species starts with GGB
unnamed_features <- tax_df %>%
  dplyr::filter(
    grepl("^GGB", Feature) |
      grepl("^GGB", dplyr::coalesce(Species, ""))
  ) %>%
  dplyr::pull(Feature)

named_features <- setdiff(
  colnames(group_time_model),
  unnamed_features
)

cat(
  "STEP 6 - Unnamed species (GGB) excluded:",
  sum(colnames(group_time_model) %in% unnamed_features),
  "| Named features tested:",
  length(named_features),
  "\n"
)

# Join taxonomy; missing or empty family/genus becomes Unclassified
add_taxonomy <- function(results) {
  results %>%
    dplyr::left_join(tax_df, by = "Feature") %>%
    dplyr::mutate(
      Family = dplyr::if_else(is_classified(Family), Family, "Unclassified"),
      Genus  = dplyr::if_else(is_classified(Genus),  Genus,  "Unclassified")
    )
}

#================================================================================
# 7. PER-FEATURE LMM
#================================================================================

fit_interaction_feature <- function(feature, abundance_mat, metadata) {
  
  df <- metadata
  df$Abundance <- as.numeric(abundance_mat[rownames(df), feature])
  
  model <- tryCatch(
    lmerTest::lmer(
      Abundance ~ Group * Timepoint + (1 | Subject_ID),
      data = df,
      REML = TRUE
    ),
    error = function(e) NULL
  )
  
  if (is.null(model)) {
    return(data.frame(
      Feature = feature, Estimate = NA_real_, P = NA_real_, Singular = NA
    ))
  }
  
  result <- broom.mixed::tidy(model, effects = "fixed") %>%
    dplyr::filter(term == "GroupHigh-fructose diet:TimepointWK4")
  
  if (nrow(result) == 0) {
    return(data.frame(
      Feature = feature, Estimate = NA_real_, P = NA_real_,
      Singular = lme4::isSingular(model)
    ))
  }
  
  data.frame(
    Feature  = feature,
    Estimate = result$estimate[1],
    P        = result$p.value[1],
    Singular = lme4::isSingular(model)
  )
}

#================================================================================
# 8. RUN ANALYSIS (named species only)
#================================================================================

results_interaction <- lapply(
  named_features,
  fit_interaction_feature,
  abundance_mat = group_time_model,
  metadata = metadata_group_time
) %>%
  dplyr::bind_rows() %>%
  dplyr::filter(!is.na(P)) %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH")) %>%
  dplyr::arrange(FDR)

cat(
  "STEP 8 - Interaction analysis:",
  nrow(results_interaction), "features tested,",
  sum(results_interaction$FDR < 0.05, na.rm = TRUE), "with FDR < 0.05\n"
)

#================================================================================
# 9. ADD TAXONOMY
#================================================================================

results_interaction <- add_taxonomy(results_interaction)

# Check: named species whose family is an unnamed bin (FGB...)
n_fgb <- sum(grepl("^FGB", results_interaction$Family))
cat("STEP 9 - Named species with an FGB family:", n_fgb, "\n")

# Optional: show those FGB families as "Unclassified" (instead of the FGB
# code) in the volcano colours. Remove the # from the two lines below.
# results_interaction <- results_interaction %>%
#   dplyr::mutate(Family = dplyr::if_else(grepl("^FGB", Family), "Unclassified", Family))

#================================================================================
# 10. NOMINALLY SIGNIFICANT FEATURES (RAW P < 0.05)
#================================================================================

sig_interaction <- results_interaction %>%
  dplyr::filter(P < 0.05) %>%
  dplyr::pull(Feature) %>%
  unique()

cat("Species with a nominally significant interaction (P < 0.05):",
    length(sig_interaction), "\n")

#================================================================================
# 11. ORDER RESULTS BY FAMILY
#================================================================================

results_interaction <- results_interaction %>%
  dplyr::arrange(Family, Genus, P)

#================================================================================
# 12. INTERACTION VOLCANO PLOT (MICROBIOME SPECIES)
# Same layout as the metabolite volcano plot:
#   theme_publication(), zero line, direction labels in the panel,
#   x-axis title centred on the whole plot
#
# Input: results_interaction, created by the code above.
#
# Reference group in the model: Low-fructose diet, so a positive
# estimate means a larger increase over time on HFD than on LFD.
#================================================================================

library(cowplot)

#--------------------------------------------------------------------------------
# Helpers (same as in the metabolite volcano script)
#--------------------------------------------------------------------------------

# Direction labels at the bottom of the panel, at the left and right edges
add_direction_strip <- function(p,
                                left_label  = "HFD < LFD",
                                right_label = "HFD > LFD",
                                position    = "bottom",
                                size        = 5 / .pt,
                                colour      = "grey30") {
  y_pos <- if (position == "top") Inf else -Inf
  v_adj <- if (position == "top") 1.5 else -0.6
  p +
    ggplot2::annotate("text", x = -Inf, y = y_pos,
                      label = paste0("← ", left_label),
                      hjust = -0.05, vjust = v_adj,
                      size = size, colour = colour, family = "Arial") +
    ggplot2::annotate("text", x = Inf, y = y_pos,
                      label = paste0(right_label, " →"),
                      hjust = 1.05, vjust = v_adj,
                      size = size, colour = colour, family = "Arial")
}

# x-axis title centred on the whole plot (not only the panel)
add_x_title_centred <- function(p, label) {
  cowplot::ggdraw(
    cowplot::add_sub(
      p, label,
      x = 0.5, hjust = 0.5,
      size = 6, fontfamily = "Arial", colour = "black",
      vpadding = grid::unit(3, "pt")
    )
  )
}

#================================================================================
# 12a. PREPARE INTERACTION DATA
#================================================================================

interaction_plot_data_species <- results_interaction %>%
  dplyr::mutate(
    significant = P < 0.05,
    neg_log10_p = -log10(pmax(P, .Machine$double.xmin))
  )

#================================================================================
# 12b. FAMILY COLOURS (significant species only)
#================================================================================

all_families <- sort(unique(
  interaction_plot_data_species$Family[interaction_plot_data_species$significant]
))

all_families <- all_families[!is.na(all_families) & all_families != ""]

family_colours <- setNames(
  scales::hue_pal()(length(all_families)),
  all_families
)

#================================================================================
# 12c. INTERACTION VOLCANO PLOT
#================================================================================

p_interaction_volcano_species <- ggplot2::ggplot(
  interaction_plot_data_species,
  ggplot2::aes(x = Estimate, y = neg_log10_p)
) +
  ggplot2::geom_point(
    data = interaction_plot_data_species %>% dplyr::filter(!significant),
    colour = "grey80",
    size = 0.6,
    stroke = 0.2,
    alpha = 0.6
  ) +
  ggplot2::geom_point(
    data = interaction_plot_data_species %>% dplyr::filter(significant),
    ggplot2::aes(colour = Family),
    size = 1,
    stroke = 0.2,
    alpha = 0.9
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.25
  ) +
  # Zero line: separates the two directions
  ggplot2::geom_vline(
    xintercept = 0,
    colour = "grey40",
    linewidth = 0.25
  ) +
  ggplot2::scale_colour_manual(
    values = family_colours,
    labels = function(x) gsub("_", " ", x),
    na.value = "black"
  ) +
  # Compact legend dots, fully opaque so the colours read
  ggplot2::guides(
    colour = ggplot2::guide_legend(override.aes = list(size = 1.2, alpha = 1))
  ) +
  ggplot2::labs(
    title = "Change in species abundance\nHFrD vs LFrD",
    x = NULL,   # x-axis title is added below the whole plot
    y = expression(-log[10]*italic(P)),
    colour = NULL
  ) +
  theme_publication(legend = "right") +
  ggplot2::theme(
    plot.title.position = "plot",
    # Bacterial family names in italics; compact legend
    legend.text          = ggplot2::element_text(size = 5, colour = "black",
                                                 face = "italic"),
    legend.key.width     = grid::unit(5, "pt"),
    legend.key.height    = grid::unit(5, "pt"),
    legend.key.spacing.y = grid::unit(0.5, "pt")
  )

# Legend stays on the plot (no second volcano to share it with)

# Interaction: the estimate is a difference in change over time
p_interaction_volcano_species <- add_direction_strip(
  p_interaction_volcano_species,
  left_label  = "Change HFD < LFD",
  right_label = "Change HFD > LFD"
)

p_interaction_volcano_species <- add_x_title_centred(
  p_interaction_volcano_species,
  paste0("Group × Visit interaction estimate (", transform_label, ")")
)

#================================================================================
# DISPLAY
#================================================================================

print(p_interaction_volcano_species)

#================================================================================
# Δ CORRELATIONS: INTERACTION SPECIES vs CLINICAL VARIABLES + DELTA HEATMAP
#
#   All species with a nominally significant Group × Time interaction
#   (P < 0.05), correlated (Spearman, both diets pooled) with the change
#   in clinical variables.
#
# Clinical input: Source data Fig. 6, sheet "Clinical variables"
#   (FCT1 and FCT2 values per participant; Δ is calculated here)
# Needs theme_publication() (same as the other figures).
#================================================================================

#--------------------------------------------------------------------------------
# Publication theme (same as the other figures); defined here only if it
# does not exist yet, so the script also runs in a fresh R session
#--------------------------------------------------------------------------------
if (!exists("theme_publication")) {
  theme_publication <- function(base_size = 6,
                                base_family = "Arial",
                                legend = "bottom",
                                line_width = 0.3) {
    
    ggplot2::theme_classic(
      base_family = base_family,
      base_size = base_size
    ) +
      ggplot2::theme(
        legend.position = legend,
        legend.title = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(size = base_size, colour = "black"),
        legend.key.width  = grid::unit(9, "pt"),
        legend.key.height = grid::unit(5, "pt"),
        legend.spacing.x  = grid::unit(3, "pt"),
        legend.spacing.y = grid::unit(2, "pt"),
        legend.margin = ggplot2::margin(t = 0, unit = "pt"),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        plot.title = ggplot2::element_text(
          hjust = 0.5, face = "bold", size = 6, colour = "black",
          margin = ggplot2::margin(b = 2, unit = "pt")
        ),
        plot.caption = ggplot2::element_text(hjust = 0, size = 5, colour = "black"),
        axis.title.y = ggplot2::element_text(
          size = base_size, colour = "black",
          margin = ggplot2::margin(r = 4, unit = "pt")
        ),
        axis.title.x = ggplot2::element_text(size = base_size, colour = "black"),
        axis.text.x = ggplot2::element_text(size = 5, colour = "black"),
        axis.text.y = ggplot2::element_text(size = 5, colour = "black"),
        axis.line = ggplot2::element_line(linewidth = line_width, colour = "black"),
        axis.ticks = ggplot2::element_line(linewidth = line_width, colour = "black"),
        axis.ticks.length = grid::unit(1.5, "pt"),
        strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = base_size, colour = "black", face = "bold"),
        plot.margin = ggplot2::margin(t = 2, r = 2, b = 2, l = 2, unit = "pt")
      )
  }
}

source_data_file  <- "Source data Fig. 5.xlsx"
source_data_sheet <- "clinical_variables"

#================================================================================
# 1. SELECT INTERACTION SPECIES
#    All species with a nominally significant interaction (P < alpha)
#================================================================================

alpha <- 0.05

sig_species <- results_interaction %>%
  dplyr::filter(!is.na(P), P < alpha)

target_features <- intersect(
  sig_species$Feature,
  colnames(group_time_model)
)

#================================================================================
# 2. Δ ABUNDANCE (WK4 - WK0) on log10 relative abundance
#    Same transformation as the LMM (group_time_model = log10)
#================================================================================

log10_long <- as.data.frame(
  group_time_model[, target_features, drop = FALSE]
) %>%
  tibble::rownames_to_column("Sample_ID") %>%
  tidyr::pivot_longer(-Sample_ID, names_to = "Feature", values_to = "log10_abund") %>%
  dplyr::left_join(
    metadata_group_time %>% dplyr::select(Sample_ID, Subject_ID, Timepoint),
    by = "Sample_ID"
  )

delta_log10 <- log10_long %>%
  dplyr::select(Feature, Subject_ID, Timepoint, log10_abund) %>%
  tidyr::pivot_wider(names_from = Timepoint, values_from = log10_abund) %>%
  dplyr::filter(!is.na(WK0), !is.na(WK4)) %>%
  dplyr::transmute(
    Feature,
    Subject_ID  = as.character(Subject_ID),
    delta_log10 = WK4 - WK0          # log10 fold change
  )

#================================================================================
# 3. CLINICAL VARIABLES FROM SOURCE DATA + Δ (log10 ratio)
#    Δ = log10(FCT2) - log10(FCT1), same scale as the species deltas
#================================================================================

clinical_source <- readxl::read_excel(
  source_data_file,
  sheet = source_data_sheet
) %>%
  dplyr::mutate(Subject_ID = as.character(Subject_ID))

# Clinical variables, in heatmap order.
# Source data columns: <key>_FCT1 and <key>_FCT2
var_keys <- c(
  "Fructose_Cmax", "UA_AUC", "CH4_AUC", "HOMA-IR",
  "AST", "ALT", "GGT", "Triglycerides", "Fibroscan_CAP"
)

# NA if either value is <= 0 or missing
log10_ratio <- function(fct2, fct1) {
  dplyr::if_else(
    !is.na(fct2) & !is.na(fct1) & fct2 > 0 & fct1 > 0,
    log10(fct2) - log10(fct1),
    NA_real_
  )
}

clinical_delta <- data.frame(Subject_ID = clinical_source$Subject_ID)

for (v in var_keys) {
  clinical_delta[[paste0(v, "_delta")]] <- log10_ratio(
    as.numeric(clinical_source[[paste0(v, "_FCT2")]]),
    as.numeric(clinical_source[[paste0(v, "_FCT1")]])
  )
}

#================================================================================
# 4. CLINICAL Δ  (log10 ratio: log10 FCT2 - log10 FCT1)
#    Relative change, same scale as Δ species (log10 fold change)
#================================================================================

# NA if either value is <= 0 or missing
log10_ratio <- function(fct2, fct1) {
  dplyr::if_else(
    !is.na(fct2) & !is.na(fct1) & fct2 > 0 & fct1 > 0,
    log10(fct2) - log10(fct1),
    NA_real_
  )
}

outcomes_delta_data <- clinical_source %>%
  dplyr::select(Subject_ID)

for (k in var_keys) {
  outcomes_delta_data[[paste0(k, "_delta")]] <- log10_ratio(
    as.numeric(clinical_source[[paste0(k, "_FCT2")]]),
    as.numeric(clinical_source[[paste0(k, "_FCT1")]])
  )
}

#================================================================================
# 5. MERGE SPECIES Δ WITH CLINICAL Δ
#================================================================================

corr_data_delta_meta <- delta_log10 %>%
  dplyr::left_join(outcomes_delta_data, by = "Subject_ID")

cat("STEP 5 - Participants with species and clinical data:",
    dplyr::n_distinct(corr_data_delta_meta$Subject_ID[
      rowSums(!is.na(corr_data_delta_meta[paste0(var_keys, "_delta")])) > 0
    ]), "\n")

#================================================================================
# 6. SPEARMAN CORRELATIONS (pooled: both diets together) + FDR
#    BH-FDR per clinical variable, across the species
#
#    Note: the diets are pooled.
#================================================================================

MIN_N_COR <- 10   # minimum number of participants per correlation

outcomes_delta <- paste0(var_keys, "_delta")

outcome_labels <- c(
  "Fructose Cmax", "Uric acid AUC", "CH4 AUC", "HOMA-IR",
  "AST", "ALT", "GGT", "Triglycerides", "VCTE CAP"
)

labels_delta <- setNames(outcome_labels, outcomes_delta)

run_meta_cor <- function(data, abundance_col, outcome) {
  data %>%
    dplyr::filter(!is.na(.data[[abundance_col]]), !is.na(.data[[outcome]])) %>%
    dplyr::group_by(Feature) %>%
    dplyr::filter(dplyr::n() >= MIN_N_COR) %>%
    dplyr::summarise(
      n = dplyr::n(),
      rho = suppressWarnings(
        cor(.data[[abundance_col]], .data[[outcome]], method = "spearman")
      ),
      p_value = suppressWarnings(
        cor.test(.data[[abundance_col]], .data[[outcome]],
                 method = "spearman", exact = FALSE)$p.value
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(outcome = outcome)
}

correlation_delta <- purrr::map_dfr(
  outcomes_delta,
  ~ run_meta_cor(corr_data_delta_meta, "delta_log10", .x)
) %>%
  dplyr::group_by(outcome) %>%
  dplyr::mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(outcome, FDR)

print(correlation_delta)

# Source data
writexl::write_xlsx(
  list(
    species_delta_correlations = correlation_delta %>%
      dplyr::mutate(
        Feature = gsub("_", " ", Feature),
        outcome = unname(labels_delta[outcome])
      ) %>%
      dplyr::select(Feature, outcome, n, rho, P = p_value, FDR)
  ),
  "supp_table_species_delta_correlations.xlsx"
)

#================================================================================
# 7. SPECIES ORDER (clustered on the delta correlations)
#================================================================================

wide_for_clust <- correlation_delta %>%
  dplyr::mutate(species_label = gsub("_", " ", Feature)) %>%
  dplyr::select(species_label, outcome, rho) %>%
  tidyr::pivot_wider(names_from = outcome, values_from = rho) %>%
  tibble::column_to_rownames("species_label")

wide_for_clust[is.na(wide_for_clust)] <- 0

species_order <- if (nrow(wide_for_clust) > 2) {
  clust <- hclust(dist(wide_for_clust))
  clust$labels[clust$order]
} else {
  rownames(wide_for_clust)
}

#================================================================================
# 8. DELTA HEATMAP
# Same layout as the metabolite delta heatmap
#================================================================================

# x-axis labels with subscripts (Cmax, CH4); other names unchanged.
# The data keep the plain names, so outcome_labels still sets the order.
clinical_axis_labels <- function(x) {
  x <- as.character(x)
  out <- dplyr::case_when(
    x == "Fructose Cmax" ~ "Fructose~C[max]",
    x == "CH4 AUC"       ~ "CH[4]~AUC",
    TRUE                 ~ paste0("'", x, "'")
  )
  parse(text = out)
}

heatmap_data_delta <- correlation_delta %>%
  dplyr::mutate(
    outcome_label = factor(unname(labels_delta[outcome]), levels = outcome_labels),
    species_label = factor(gsub("_", " ", Feature), levels = species_order),
    sig = dplyr::case_when(
      FDR < 0.001 ~ "***",
      FDR < 0.01  ~ "**",
      FDR < 0.05  ~ "*",
      TRUE        ~ ""
    )
  )

p_heatmap_delta <- ggplot2::ggplot(
  heatmap_data_delta,
  ggplot2::aes(x = outcome_label, y = species_label, fill = rho)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.25) +
  ggplot2::geom_text(
    ggplot2::aes(label = sig),
    size = 7 / .pt,
    vjust = 0.75,
    family = "Arial"
  ) +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1),
    breaks = c(-1, 0, 1),      # fewer labels: compact colour bar
    name = expression(rho)     # "Spearman" is in the figure legend
  ) +
  ggplot2::scale_x_discrete(labels = clinical_axis_labels, expand = c(0, 0)) +
  ggplot2::scale_y_discrete(expand = c(0, 0)) +
  # Colour bar horizontal, below the plot; rho to the left of the bar
  ggplot2::guides(
    fill = ggplot2::guide_colourbar(
      title.position = "left",
      title.vjust = 0.9,
      # Exact bar size, set in the guide itself (in ggplot2 >= 3.5 the bar
      # length from the theme is multiplied by 5)
      theme = ggplot2::theme(
        legend.key.width  = grid::unit(60, "pt"),   # bar length, ~21 mm
        legend.key.height = grid::unit(3.5, "pt")   # bar thickness
      )
    )
  ) +
  ggplot2::labs(
    title = "Changes in species vs clinical variables",
    # No axis titles: the names speak for themselves, and the units go in
    # the figure legend: species Δ CLR, clinical variables log ratio
    x = NULL,
    y = NULL
  ) +
  theme_publication(legend = "bottom") +
  ggplot2::theme(
    # Title centred over the tiles
    plot.title.position = "panel",
    plot.title = ggplot2::element_text(hjust = 0.5),
    # 45-degree clinical labels
    axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1,
                                         size = 5, colour = "black"),
    # species names in italics, 5 pt so a long list still fits
    axis.text.y  = ggplot2::element_text(size = 5, colour = "black",
                                         face = "italic"),
    # no axis lines or ticks on a heatmap
    axis.line    = ggplot2::element_blank(),
    axis.ticks   = ggplot2::element_blank(),
    # colour bar below the plot: horizontal, slim, short
    legend.title = ggplot2::element_text(size = 6, colour = "black"),
    legend.direction     = "horizontal",
    legend.justification = "center",
    legend.box.spacing   = grid::unit(1, "pt"),
    legend.margin        = ggplot2::margin(0, 0, 0, 0)
  )

print(p_heatmap_delta)

# ==================================================================
# ==================================================================
# SPECIES WITH SIGNIFICANT Δ CORRELATIONS:
# CHANGE FROM BASELINE PER DIET (same layout as the ceramide panel)
#
# For each species with at least one significant correlation with a
# clinical variable (BH-FDR < 0.05 in correlation_delta)
# ==================================================================
# ==================================================================

GROUP_LEVELS <- c("Low-fructose diet", "High-fructose diet")

# Group mean ± 95% CI
GROUP_COLOURS <- c(
  "Low-fructose diet"  = "#873027",
  "High-fructose diet" = "#224B63"
)

# Individual participants
GROUP_COLOURS_LIGHT <- c(
  "Low-fructose diet"  = "#873027",
  "High-fructose diet" = "#224B63"
)

GROUP_SHORT <- c(
  "Low-fructose diet"  = "LFrD",
  "High-fructose diet" = "HFrD"
)

# Significance threshold for the correlations
COR_FDR <- 0.05

#--------------------------------------------------
# P label as plotmath text (same rule as the other figures):
#   p < 0.05 -> italic P with two digits after the first non-zero digit
#   otherwise -> NS
#--------------------------------------------------
p_plotmath <- function(p, prefix = NULL) {
  if (is.na(p)) return("''")
  if (p < 0.05) {
    digits <- floor(-log10(p)) + 2
    txt <- paste0("italic(P) == '", formatC(p, format = "f", digits = digits), "'")
  } else {
    txt <- "'NS'"
  }
  if (!is.null(prefix)) txt <- paste0("'", prefix, "'~", txt)
  txt
}

y_label <- expression("Change from baseline (log"[10]*" relative abundance)")

# ==================================================================
# STEP 1: SPECIES WITH A SIGNIFICANT CORRELATION (FDR < COR_FDR)
# ==================================================================

sig_cor <- correlation_delta %>%
  dplyr::filter(!is.na(FDR), FDR < COR_FDR) %>%
  dplyr::arrange(FDR)

selected_species <- unique(sig_cor$Feature)

# ==================================================================
# STEP 2: ONE FUNCTION PER SPECIES
#   Same model as the interaction analysis:
#   abundance ~ Group * Timepoint + (1 | Subject_ID)
# ==================================================================

make_species_change_plot <- function(feature) {
  
  #-------------------------------
  # Data for this species
  #-------------------------------
  species_data <- metadata_group_time %>%
    as.data.frame() %>%
    dplyr::mutate(
      abundance  = as.numeric(group_time_model[Sample_ID, feature]),
      Group      = factor(as.character(Group), levels = GROUP_LEVELS),
      Timepoint  = factor(as.character(Timepoint), levels = c("WK0", "WK4")),
      Subject_ID = factor(Subject_ID)
    ) %>%
    dplyr::select(Subject_ID, Group, Timepoint, abundance)
  
  #-------------------------------
  # Interaction P (from the main analysis)
  #-------------------------------
  interaction_p <- results_interaction$P[results_interaction$Feature == feature][1]
  
  #-------------------------------
  # LMM + within-group change (WK4 - WK0) with 95% CI and P
  #-------------------------------
  species_model <- lmerTest::lmer(
    abundance ~ Group * Timepoint + (1 | Subject_ID),
    data = species_data,
    REML = TRUE
  )
  
  within_change <- emmeans::emmeans(
    species_model,
    ~ Timepoint | Group,
    lmer.df = "satterthwaite"
  ) %>%
    emmeans::contrast(method = "revpairwise") %>%   # WK4 - WK0
    summary(infer = c(TRUE, TRUE)) %>%
    as.data.frame() %>%
    dplyr::transmute(
      Group     = factor(as.character(Group), levels = GROUP_LEVELS),
      change    = estimate,
      conf.low  = lower.CL,
      conf.high = upper.CL,
      p.value
    )
  
  cat("\n", gsub("_", " ", feature),
      "- change from baseline per diet (for the text):\n")
  print(as.data.frame(within_change), digits = 3)
  cat("  Interaction P =", signif(interaction_p, 3), "\n")
  
  #-------------------------------
  # Change per participant
  #-------------------------------
  species_delta <- species_data %>%
    tidyr::pivot_wider(names_from = Timepoint, values_from = abundance) %>%
    dplyr::filter(!is.na(WK0), !is.na(WK4)) %>%
    dplyr::mutate(delta = WK4 - WK0)
  
  n_by_group <- species_delta %>%
    dplyr::count(Group, .drop = FALSE)
  
  x_labs <- setNames(
    paste0(GROUP_SHORT[as.character(n_by_group$Group)], "\n(n = ", n_by_group$n, ")"),
    as.character(n_by_group$Group)
  )
  
  #-------------------------------
  # Plot (same layout as the ceramide panel)
  #-------------------------------
  set.seed(42)   # same jitter every run
  
  ggplot2::ggplot(
    species_delta,
    ggplot2::aes(x = Group, y = delta)
  ) +
    # No change
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.25,
      colour = "grey50"
    ) +
    # Individual participants
    ggplot2::geom_jitter(
      ggplot2::aes(colour = Group),
      width = 0.10,
      height = 0,
      size = 1.1,
      stroke = 0.2,
      alpha = 0.85
    ) +
    ggplot2::scale_colour_manual(
      values = GROUP_COLOURS_LIGHT
    ) +
    # LMM estimate of the change ± 95% CI, next to the points
    ggplot2::geom_errorbar(
      data = within_change,
      ggplot2::aes(x = Group, ymin = conf.low, ymax = conf.high),
      inherit.aes = FALSE,
      width = 0.08,
      linewidth = 0.3,
      colour = unname(GROUP_COLOURS[as.character(within_change$Group)]),
      position = ggplot2::position_nudge(x = 0.25)
    ) +
    ggplot2::geom_point(
      data = within_change,
      ggplot2::aes(x = Group, y = change),
      inherit.aes = FALSE,
      size = 1.3,
      colour = unname(GROUP_COLOURS[as.character(within_change$Group)]),
      position = ggplot2::position_nudge(x = 0.25)
    ) +
    # Interaction P at the top
    ggplot2::annotate(
      "text",
      x = 1.5, y = Inf,
      label = p_plotmath(interaction_p, prefix = "Interaction"),
      parse = TRUE,
      vjust = 1.2,
      size = 5 / .pt,
      family = "Arial"
    ) +
    ggplot2::scale_x_discrete(
      labels = x_labs,
      expand = ggplot2::expansion(add = 0.9)
    ) +
    # Room above the points for the P label
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.05, 0.15))
    ) +
    ggplot2::labs(
      title = gsub("_", " ", feature),
      x = NULL,
      y = y_label
    ) +
    theme_publication(legend = "none") +
    ggplot2::theme(
      # Species name in bold italics
      plot.title = ggplot2::element_text(face = "bold.italic")
    ) +
    ggplot2::coord_cartesian(clip = "off")
}


# ==================================================================
# STEP 3: PLOTS FOR ALL SELECTED SPECIES
# ==================================================================

species_change_plots <- lapply(selected_species, make_species_change_plot)
names(species_change_plots) <- selected_species

for (p in species_change_plots) {
  print(p)
}

# All species side by side (up to 4 per row), e.g. for a figure panel
p_species_change_grid <- cowplot::plot_grid(
  plotlist = species_change_plots,
  ncol = min(4, length(species_change_plots))
)

print(p_species_change_grid)
