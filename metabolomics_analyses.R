# ERIE 
# Run this script with the project folder as the working directory

#Library
library(readxl)
library(dplyr)
library(phyloseq)


# ============================================================
# Load ERIE metabolomics data
#
# The metabolomics data are available under controlled access
# from the European Genome-phenome Archive (EGA); see the Data
# availability statement for the accession number.
# ============================================================
unzip(
  "Metabolomics/Metabolon.ERIE.zip",
  exdir = "Metabolomics/Metabolon.ERIE"
)

ERIE_metabolomics_ps <- readRDS("Metabolomics/Metabolon.ERIE/Metabolon.ps.ERIE.B.RDS")

#----------------------------------------------------------------------------
# Load randomization data (Subject_ID and Group)
ERIE_metadata <- as.data.frame(
  readxl::read_excel(
    "Source data Fig. 4.xlsx",
    sheet = "randomization_data"
  )
)

# ============================================================
# ERIE PLASMA METABOLOMICS
# PRIMARY ANALYSIS: DIET (within-diet only)
#
# Log2 abundances, half-minimum imputation
# PCA (z-scored) + PERMANOVA (Euclidean on log2)
#
# Baseline (FCT1) vs post-intervention (FCT2), tested separately
# within the high- and low-fructose diet groups.
# Paired design: Subject_ID in the model, permutations within subject,
# so between-subject covariates (Age, Sex) are controlled by design.
# ============================================================

# -------------------------
# 1. Extract sample data from phyloseq, update
# -------------------------
ERIE_metabolomics_sampledata <- data.frame(sample_data(ERIE_metabolomics_ps))

ERIE_metabolomics_sampledata$SampleID <- rownames(ERIE_metabolomics_sampledata)

ERIE_metabolomics_sampledata <- ERIE_metabolomics_sampledata %>%
  dplyr::mutate(
    CLIENT_SAMPLE_ID = gsub("ER0011", "ER011", CLIENT_SAMPLE_ID),
    CLIENT_SAMPLE_ID = gsub("ER0016", "ER016", CLIENT_SAMPLE_ID),
    
    SUBJECT_OR_ANIMAL_ID = gsub("ER0011", "ER011", SUBJECT_OR_ANIMAL_ID),
    SUBJECT_OR_ANIMAL_ID = gsub("ER0016", "ER016", SUBJECT_OR_ANIMAL_ID)
  ) %>%
  dplyr::mutate(
    TIME_POINT = dplyr::case_when(
      TIME_POINT == "wk0" ~ "FCT1",
      TIME_POINT == "wk4" ~ "FCT2",
      TRUE ~ TIME_POINT
    )
  ) %>%
  dplyr::rename(Subject_ID = SUBJECT_OR_ANIMAL_ID)

# -------------------------
# 2. JOIN DIET GROUP
# -------------------------
ERIE_metabolomics_sampledata <- ERIE_metabolomics_sampledata %>%
  dplyr::left_join(
    ERIE_metadata %>% dplyr::select(Subject_ID, Group),
    by = "Subject_ID"
  )

# -------------------------
# 3. PUT BACK INTO PHYLOSEQ
# -------------------------
rownames(ERIE_metabolomics_sampledata) <- ERIE_metabolomics_sampledata$SampleID
ERIE_metabolomics_sampledata$SampleID <- NULL
sample_data(ERIE_metabolomics_ps) <- sample_data(ERIE_metabolomics_sampledata)

# ============================================================
# 4. IMPUTE + LOG2 (batch-corrected phyloseq)
# ============================================================
replace_zeros_halfmin <- function(x) {
  min_nonzero <- min(x[x > 0], na.rm = TRUE)
  if (is.finite(min_nonzero)) {
    x[x == 0] <- min_nonzero / 2
  }
  x
}

ps.BATCH <- ERIE_metabolomics_ps

otu_mat_raw <- as(otu_table(ps.BATCH), "matrix")
if (!taxa_are_rows(ps.BATCH)) {
  otu_mat_raw <- t(otu_mat_raw)
}

feature_missingness <- apply(otu_mat_raw, 1, function(x) mean(is.na(x) | x == 0))

keep_structural <- feature_missingness < 1  # only drop fully-absent features
ps.BATCH.structural <- prune_taxa(keep_structural, ps.BATCH)

ps.BATCH.WI <- ps.BATCH.structural
otu_table(ps.BATCH.WI) <- otu_table(
  apply(otu_table(ps.BATCH.WI), 2, replace_zeros_halfmin),
  taxa_are_rows = taxa_are_rows(ps.BATCH.WI)
)
otu_table(ps.BATCH.WI) <- otu_table(
  log2(otu_table(ps.BATCH.WI)),
  taxa_are_rows = taxa_are_rows(ps.BATCH.WI)
)

# ==============================================================
# BRANCH A: PCA / PERMANOVA — no prevalence filter
# ==============================================================
metabolomics_matrix_PCA <- as(otu_table(ps.BATCH.WI), "matrix")
if (taxa_are_rows(ps.BATCH.WI)) metabolomics_matrix_PCA <- t(metabolomics_matrix_PCA)
metabolomics_matrix_PCA <- apply(metabolomics_matrix_PCA, 2, as.numeric)
rownames(metabolomics_matrix_PCA) <- rownames(sample_data(ps.BATCH.WI))

feature_sd <- apply(metabolomics_matrix_PCA, 2, sd, na.rm = TRUE)
metabolomics_matrix_PCA <- metabolomics_matrix_PCA[, feature_sd > 0, drop = FALSE]
metabolomics_matrix_PCA <- metabolomics_matrix_PCA[
  , colSums(is.na(metabolomics_matrix_PCA)) < nrow(metabolomics_matrix_PCA),
  drop = FALSE
]

# ==============================================================
# BRANCH B: differential testing — 20% prevalence filter
# ==============================================================
# Prevalence is checked on the ORIGINAL zero pattern, not post-imputation
feature_missingness_20 <- feature_missingness[keep_structural]
keep_20pct <- feature_missingness_20 <= 0.20

ps.BATCH.WI.filtered <- prune_taxa(keep_20pct, ps.BATCH.WI)

metabolomics_matrix_filtered <- as(otu_table(ps.BATCH.WI.filtered), "matrix")
if (taxa_are_rows(ps.BATCH.WI.filtered)) metabolomics_matrix_filtered <- t(metabolomics_matrix_filtered)
metabolomics_matrix_filtered <- apply(metabolomics_matrix_filtered, 2, as.numeric)
rownames(metabolomics_matrix_filtered) <- rownames(sample_data(ps.BATCH.WI.filtered))

# ============================================================
# 5. EXTRACT METADATA + MATRICES
# ============================================================
metabolomics_metadata <- as.data.frame(sample_data(ps.BATCH.WI))

metabolomics_metadata_df <- data.frame(
  Group      = as.character(metabolomics_metadata$Group),
  TIME_POINT = as.character(metabolomics_metadata$TIME_POINT),
  Subject_ID = as.character(metabolomics_metadata$Subject_ID),
  row.names  = rownames(metabolomics_metadata)
)

# Log2 matrix (PERMANOVA) and z-scored matrix (PCA)
matrix_diet_log_PCA <- as.matrix(metabolomics_matrix_PCA)
matrix_diet_z_PCA   <- as.matrix(scale(matrix_diet_log_PCA))

stopifnot(
  identical(rownames(matrix_diet_log_PCA), rownames(metabolomics_metadata_df)),
  identical(rownames(matrix_diet_z_PCA),   rownames(metabolomics_metadata_df))
)

# Subjects with both visits
paired_ids <- metabolomics_metadata_df %>%
  dplyr::group_by(Subject_ID) %>%
  dplyr::filter(dplyr::n_distinct(TIME_POINT) == 2) %>%
  dplyr::pull(Subject_ID) %>%
  unique()

cat(
  "Subjects with both visits:", length(paired_ids),
  "of", dplyr::n_distinct(metabolomics_metadata_df$Subject_ID), "\n"
)

# ============================================================
# 6. WITHIN-DIET PERMANOVA + DISPERSION (helper)
#
# PERMANOVA uses LOG2 (Euclidean), NOT z-scores.
# ============================================================
n_perm <- 999

run_within_diet <- function(diet) {
  
  idx <- metabolomics_metadata_df$Group %in% diet &
    metabolomics_metadata_df$Subject_ID %in% paired_ids
  
  meta <- metabolomics_metadata_df[idx, , drop = FALSE]
  meta$Subject_ID <- factor(meta$Subject_ID)
  meta$TIME_POINT <- factor(meta$TIME_POINT, levels = c("FCT1", "FCT2"))
  
  dist_log <- dist(matrix_diet_log_PCA[idx, , drop = FALSE])
  
  perm <- permute::how(nperm = n_perm, blocks = meta$Subject_ID)
  
  set.seed(42)
  permanova <- vegan::adonis2(
    dist_log ~ Subject_ID + TIME_POINT,
    data = meta,
    permutations = perm,
    by = "margin"
  )
  
  set.seed(42)
  disp_test <- vegan::permutest(
    vegan::betadisper(dist_log, meta$TIME_POINT),
    permutations = permute::how(nperm = n_perm, blocks = meta$Subject_ID)
  )
  
  time_row <- which(rownames(permanova) == "TIME_POINT")
  
  stat_label <- sprintf(
    "PERMANOVA\nR² = %.3f\nP = %.3g",
    permanova$R2[time_row],
    permanova$`Pr(>F)`[time_row]
  )
  
  cat("\n==============================\n", diet, "\n==============================\n")
  print(permanova)
  print(disp_test)
  
  list(
    idx        = idx,
    metadata   = meta,
    permanova  = permanova,
    disp_test  = disp_test,
    stat_label = stat_label
  )
}

res_high <- run_within_diet("High-fructose diet")
res_low  <- run_within_diet("Low-fructose diet")

#==================================================
# Publication theme
#==================================================
theme_publication <- function(base_size = 6,
                              base_family = "Arial",
                              legend = "bottom",
                              line_width = 0.3) {
  
  ggplot2::theme_classic(
    base_family = base_family,
    base_size = base_size
  ) +
    ggplot2::theme(
      
      # Legend
      legend.position = legend,
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = base_size, colour = "black"),
      legend.key.width  = grid::unit(9, "pt"),
      legend.key.height = grid::unit(5, "pt"),
      legend.spacing.x  = grid::unit(3, "pt"),
      legend.spacing.y  = grid::unit(2, "pt"),
      legend.margin = ggplot2::margin(t = 0, unit = "pt"),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      
      # Panel title: bold, centred
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        face = "bold",
        size = 6,
        colour = "black",
        margin = ggplot2::margin(b = 2, unit = "pt")
      ),
      
      # Caption: small, left-aligned, wraps under the panel
      plot.caption = ggplot2::element_text(
        hjust = 0,
        size = 5,
        colour = "black"
      ),
      
      # Axis titles
      axis.title.y = ggplot2::element_text(
        size = base_size, colour = "black",
        margin = ggplot2::margin(r = 4, unit = "pt")
      ),
      axis.title.x = ggplot2::element_text(size = base_size, colour = "black"),
      
      # Axis text
      axis.text.x = ggplot2::element_text(size = 5, colour = "black"),
      axis.text.y = ggplot2::element_text(size = 5, colour = "black"),
      
      # Axes and ticks
      axis.line  = ggplot2::element_line(linewidth = line_width, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = line_width, colour = "black"),
      axis.ticks.length = grid::unit(1.5, "pt"),
      
      # Strip (for facets, if used)
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(size = base_size, colour = "black", face = "bold"),
      
      # Margins
      plot.margin = ggplot2::margin(t = 2, r = 2, b = 2, l = 2, unit = "pt")
    )
}

# ============================================================
# 7. PCA PLOTS — HIGH- AND LOW-FRUCTOSE DIET
# Baseline vs Post-intervention (PCA run within each diet)
# ============================================================

PCA_TITLE_PREFIX <- "Plasma metabolome"

PCA_COLOURS_HIGH <- c(FCT1 = "#77AECD", FCT2 = "#224B63")
PCA_COLOURS_LOW  <- c(FCT1 = "#EF8274", FCT2 = "#873027")

make_pca_plot <- function(res, diet, colours, title_prefix = PCA_TITLE_PREFIX) {
  
  pca <- prcomp(
    matrix_diet_z_PCA[res$idx, , drop = FALSE],
    center = TRUE,
    scale. = FALSE
  )
  
  pca_var <- round(summary(pca)$importance[2, 1:2] * 100, 1)
  
  pca_df <- data.frame(
    PC1        = pca$x[, 1],
    PC2        = pca$x[, 2],
    TIME_POINT = res$metadata$TIME_POINT,
    Subject_ID = res$metadata$Subject_ID
  )
  
  n_subj <- dplyr::n_distinct(pca_df$Subject_ID)
  
  # One-line title, e.g. "Plasma metabolome: LFrD (n = 17)"
  plot_title <- paste0(
    if (!is.null(title_prefix)) paste0(title_prefix, ": ") else "",
    diet, " (n = ", n_subj, ")"
  )
  
  ggplot2::ggplot(
    pca_df,
    ggplot2::aes(x = PC1, y = PC2, colour = TIME_POINT)
  ) +
    ggplot2::geom_point(size = 1.2, alpha = 0.8) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = TIME_POINT),
      linewidth = 0.3
    ) +
    ggplot2::annotate(
      "label",
      x = Inf, y = Inf,
      label = res$stat_label,
      hjust = 1.05, vjust = 1.1,
      size = 5 / ggplot2::.pt,          # 5 pt text
      family = "Arial",
      fill = "white",
      linewidth = 0.2,                  # border; use label.size = 0.2 on ggplot2 < 4.0
      label.padding = grid::unit(1.5, "pt"),
      lineheight = 0.9
    ) +
    ggplot2::scale_colour_manual(
      values = colours,
      labels = c(FCT1 = "Baseline", FCT2 = "Post-intervention")
    ) +
    ggplot2::labs(
      title = plot_title,
      x = paste0("PC1 (", pca_var[1], "% variance)"),
      y = paste0("PC2 (", pca_var[2], "% variance)"),
      colour = NULL
    ) +
    # Same theme as the other figures (5–7 pt, Arial, 0.3 lines)
    theme_publication(legend = "top")
}

PCA_high <- make_pca_plot(res_high, "HFrD", PCA_COLOURS_HIGH)
PCA_low  <- make_pca_plot(res_low,  "LFrD", PCA_COLOURS_LOW)

# ============================================================
# DISPLAY
# ============================================================

PCA_high
PCA_low

# ==================================================================
# METABOLITES: GROUP × TIME-POINT INTERACTION
# ==================================================================

library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(broom.mixed)

alpha <- 0.05

# ==================================================================
# STEP 0: METABOLITE ANNOTATION + EXCLUDE UNKNOWN METABOLITES
# Unknown = TYPE == "UNNAMED"
# ==================================================================

tax_df <- as.data.frame(
  tax_table(ps.BATCH.WI)
) %>%
  tibble::rownames_to_column(
    "feature_id"
  )

unknown_features <- tax_df %>%
  dplyr::filter(
    toupper(trimws(TYPE)) == "UNNAMED"
  ) %>%
  dplyr::pull(feature_id)

known_features <- setdiff(
  colnames(metabolomics_matrix_filtered),
  unknown_features
)

cat(
  "STEP 0 - Unknown metabolites excluded:",
  sum(colnames(metabolomics_matrix_filtered) %in% unknown_features),
  "| Remaining features:",
  length(known_features),
  "\n"
)

metabolomics_matrix_known <- metabolomics_matrix_filtered[
  , known_features,
  drop = FALSE
]

tax_df <- tax_df %>%
  dplyr::filter(
    !feature_id %in% unknown_features
  )


# ==================================================================
# CREATE LONG-FORMAT METABOLOMICS DATA
# ==================================================================

metabolomics_long <- as.data.frame(
  metabolomics_matrix_known
)

metabolomics_long$Sample_ID <- rownames(
  metabolomics_long
)

metabolomics_long <- metabolomics_long %>%
  tidyr::pivot_longer(
    cols = -Sample_ID,
    names_to = "feature_id",
    values_to = "abundance"
  )

metabolomics_long <- metabolomics_long %>%
  dplyr::left_join(
    metabolomics_metadata_df %>%
      tibble::rownames_to_column("Sample_ID"),
    by = "Sample_ID"
  )

metabolomics_long <- metabolomics_long %>%
  dplyr::mutate(
    feature_id = as.character(feature_id),
    Subject_ID = as.factor(Subject_ID),
    Group = factor(
      Group,
      levels = c(
        "Low-fructose diet",
        "High-fructose diet"
      )
    ),
    TIME_POINT = factor(
      TIME_POINT,
      levels = c(
        "FCT1",
        "FCT2"
      )
    ),
  )

# ==================================================================
# STEP 1: GROUP × TIME-POINT INTERACTION ANALYSIS
# Satterthwaite p-values + BH FDR
# ==================================================================

results_interaction <- metabolomics_long %>%
  dplyr::group_by(feature_id) %>%
  tidyr::nest() %>%
  dplyr::mutate(
    model = purrr::map(
      data,
      ~ tryCatch(
        lmerTest::lmer(
          abundance ~ Group * TIME_POINT +
            (1 | Subject_ID),
          data = .x,
          REML = TRUE
        ),
        error = function(e) NULL
      )
    ),
    result = purrr::map(
      model,
      ~ if (is.null(.x)) {
        tibble::tibble(
          term = NA_character_,
          estimate = NA_real_,
          p.value = NA_real_
        )
      } else {
        broom.mixed::tidy(
          .x,
          effects = "fixed"
        )
      }
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    feature_id,
    result
  ) %>%
  tidyr::unnest(result) %>%
  dplyr::filter(
    term == "GroupHigh-fructose diet:TIME_POINTFCT2"
  ) %>%
  dplyr::mutate(
    p_adj = p.adjust(
      p.value,
      method = "BH"
    )
  )

cat(
  "STEP 1 - Interaction analysis:",
  nrow(results_interaction),
  "features tested,",
  sum(
    results_interaction$p_adj < alpha,
    na.rm = TRUE
  ),
  "significant\n"
)


# ==================================================================
# STEP 2: METABOLITE ANNOTATION
# (tax_df was created and filtered in STEP 0)
# ==================================================================

results_interaction <- results_interaction %>%
  dplyr::left_join(
    tax_df,
    by = "feature_id"
  )

# ==================================================================
# STEP 3: SUPER PATHWAY COLOUR PALETTE
# ==================================================================

all_pathways <- sort(
  unique(
    as.character(
      results_interaction$SUPER_PATHWAY
    )
  )
)

all_pathways <- all_pathways[
  !is.na(all_pathways) &
    all_pathways != ""
]

pathway_colors <- setNames(
  scales::hue_pal()(length(all_pathways)),
  all_pathways
)

# ==================================================================
# AXIS DIRECTION SETTINGS (METABOLITE VOLCANO PLOT)
#
# Reference group in the model: Low-fructose diet, so a positive
# estimate means a larger increase over time on HFD than on LFD.
#
# The LMM is fitted on log2 abundance, so the estimates are in log2
# units: the interaction estimate is the difference between the groups
# in log2 fold change over time.
# ==================================================================

EST_UNIT  <- "log2 FC"             # set to "" to leave the unit out
unit_text <- if (nzchar(EST_UNIT)) paste0(" (", EST_UNIT, ")") else ""

# x-axis title
x_lab_interaction <- paste0("Group × Visit interaction estimate", unit_text)

# Side labels: difference in change over time
interaction_left  <- "Change HFD < LFD"
interaction_right <- "Change HFD > LFD"

#--------------------------------------------------
# add_direction_strip(): direction labels at the bottom of the panel
#--------------------------------------------------
add_direction_strip <- function(p,
                                left_label  = "HFrD < LFrD",
                                right_label = "HFrD > LFrD",
                                position    = "bottom",
                                size        = 5 / .pt,
                                colour      = "grey30") {
  y_pos <- if (position == "top") Inf else -Inf
  v_adj <- if (position == "top") 1.5 else -0.6
  
  p +
    ggplot2::annotate(
      "text", x = -Inf, y = y_pos,
      label = paste0("← ", left_label),
      hjust = -0.05, vjust = v_adj,
      size = size, colour = colour, family = "Arial"
    ) +
    ggplot2::annotate(
      "text", x = Inf, y = y_pos,
      label = paste0(right_label, " →"),
      hjust = 1.05, vjust = v_adj,
      size = size, colour = colour, family = "Arial"
    )
}

#--------------------------------------------------
# add_x_title_centred(): x-axis title centred on the whole plot
#--------------------------------------------------
add_x_title_centred <- function(p, label) {
  cowplot::ggdraw(
    cowplot::add_sub(
      p, label,
      x = 0.5, hjust = 0.5,
      size = 6, fontfamily = "Arial", colour = "black",
      vpadding = grid::unit(3, "pt")   # space above (and below) the title
    )
  )
}

# ==================================================================
# STEP 3a: INTERACTION VOLCANO PLOT
# ==================================================================

# ==================================================================
# HELPER: direction arrows INSIDE the panel (continuous y axis, volcano)
# ==================================================================

add_direction_inside_cont <- function(p,
                                      left_label  = "Change\nHFrD < LFrD",
                                      right_label = "Change\nHFrD > LFrD",
                                      arrow_frac  = 0.08,   # arrow length, share of x range
                                      band        = 0.14) { # empty band, share of y range
  
  pp      <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  x_range <- pp$x.range
  y_range <- pp$y.range
  x_span  <- diff(x_range)
  y_span  <- diff(y_range)
  gap     <- 0.02 * x_span
  arr_len <- arrow_frac * x_span
  
  y_low <- y_range[1] - band * y_span   # new bottom of the panel
  y_pos <- y_range[1] - 0.5 * band * y_span
  
  p +
    # no tick labels in the empty band
    ggplot2::scale_y_continuous(
      breaks = function(lim) {
        br <- scales::breaks_pretty()(lim)
        br[br >= 0]
      }
    ) +
    ggplot2::coord_cartesian(
      xlim = x_range,
      ylim = c(y_low, y_range[2]),
      expand = FALSE
    ) +
    ggplot2::annotate(
      "segment", x = -gap, xend = -gap - arr_len, y = y_pos, yend = y_pos,
      linewidth = 0.25,
      arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed")
    ) +
    ggplot2::annotate(
      "text", x = -gap - arr_len - 0.01 * x_span, y = y_pos,
      label = left_label, hjust = 1, size = 5 / .pt, family = "Arial",
      lineheight = 0.9
    ) +
    ggplot2::annotate(
      "segment", x = gap, xend = gap + arr_len, y = y_pos, yend = y_pos,
      linewidth = 0.25,
      arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed")
    ) +
    ggplot2::annotate(
      "text", x = gap + arr_len + 0.01 * x_span, y = y_pos,
      label = right_label, hjust = 0, size = 5 / .pt, family = "Arial",
      lineheight = 0.9
    )
}

interaction_plot_data <- results_interaction %>%
  dplyr::mutate(
    significant = p.value < alpha,
    neg_log10_p = -log10(p.value),
    pathway = dplyr::if_else(
      significant,
      as.character(SUPER_PATHWAY),
      "Not significant"
    ),
    pathway = dplyr::if_else(
      is.na(pathway) | pathway == "",
      "Unannotated",
      pathway
    )
  )

p_interaction_volcano <- ggplot2::ggplot(
  interaction_plot_data,
  ggplot2::aes(
    x = estimate,
    y = neg_log10_p
  )
) +
  ggplot2::geom_point(
    data = interaction_plot_data %>%
      dplyr::filter(!significant),
    colour = "grey80",
    size = 0.6,
    stroke = 0.2,
    alpha = 0.6
  ) +
  ggplot2::geom_point(
    data = interaction_plot_data %>%
      dplyr::filter(significant),
    ggplot2::aes(colour = pathway),
    size = 1,
    stroke = 0.2,
    alpha = 0.9
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(alpha),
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
    values = c(
      pathway_colors,
      "Unannotated" = "grey50",
      "Not significant" = "grey80"
    ),
    drop = FALSE
  ) +
  # Legend dots a little larger than the plotted points, so the colours read
  ggplot2::guides(
    colour = ggplot2::guide_legend(override.aes = list(size = 1.2, alpha = 1))
  ) +
  ggplot2::labs(
    title = "Change in metabolite abundance\nHFrD vs LFrD",
    x = x_lab_interaction,   # normal axis title: centred under the panel
    y = expression(-log[10]*italic(P)),
    colour = NULL
  ) +
  theme_publication(legend = "right") +
  ggplot2::theme(
    # Title centred over the panel (not over panel + legend)
    plot.title.position = "panel",
    # Compact legend: 5 pt text, small keys, tight spacing
    legend.text       = ggplot2::element_text(size = 5, colour = "black"),
    legend.key.width  = grid::unit(5, "pt"),
    legend.key.height = grid::unit(5, "pt"),
    legend.key.spacing.y = grid::unit(0.5, "pt")
  )

# Direction arrows inside the panel, below the lowest points
p_interaction_volcano <- add_direction_inside_cont(
  p_interaction_volcano,
  left_label  = "Change\nHFrD < LFrD",
  right_label = "Change\nHFrD > LFrD"
)

print(p_interaction_volcano)

# ==================================================================
# LIPIDS WITH A NOMINALLY SIGNIFICANT GROUP × VISIT INTERACTION
# Bar plot of interaction estimates with 95% CI and direction arrows
# ==================================================================

library(dplyr)
library(ggplot2)

# ============================================================
# HELPER: direction arrows INSIDE the panel
# ============================================================

add_direction_inside <- function(p,
                                 left_label  = "Change\nHFrD < LFrD",
                                 right_label = "Change\nHFrD > LFrD",
                                 arrow_frac  = 0.10,   # arrow length, share of x range
                                 band        = 2.8,    # empty band below the rows, in rows (room for 2 lines)
                                 y_pos       = NULL) { # height of the arrows; default: middle of the band
  
  # Middle of the empty band (row 1 is the lowest bar; the band runs from
  # 1 - band to 1), so the two-line labels clear both the bar and the axis
  if (is.null(y_pos)) y_pos <- 1 - band / 2
  
  x_range <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x.range
  x_span  <- diff(x_range)
  gap     <- 0.02 * x_span
  arr_len <- arrow_frac * x_span
  
  p +
    ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(band, 0.6))) +
    ggplot2::annotate(
      "segment", x = -gap, xend = -gap - arr_len, y = y_pos, yend = y_pos,
      linewidth = 0.25,
      arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed")
    ) +
    ggplot2::annotate(
      "text", x = -gap - arr_len - 0.01 * x_span, y = y_pos,
      label = left_label, hjust = 1, size = 5 / .pt, family = "Arial",
      lineheight = 0.9
    ) +
    ggplot2::annotate(
      "segment", x = gap, xend = gap + arr_len, y = y_pos, yend = y_pos,
      linewidth = 0.25,
      arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed")
    ) +
    ggplot2::annotate(
      "text", x = gap + arr_len + 0.01 * x_span, y = y_pos,
      label = right_label, hjust = 0, size = 5 / .pt, family = "Arial",
      lineheight = 0.9
    )
}

# Panel title style
panel_title_theme <- ggplot2::theme(
  plot.title = ggplot2::element_text(
    family = "Arial", size = 6, face = "bold", colour = "black",
    hjust = 0.5, margin = ggplot2::margin(b = 2, unit = "pt")
  )
)

# ==================================================================
# SELECT LIPIDS WITH A NOMINALLY SIGNIFICANT INTERACTION
# Raw P < alpha (unadjusted), same as the volcano plot.
# ==================================================================

sig_lipid_interaction <- results_interaction %>%
  dplyr::filter(
    !is.na(p.value),
    p.value < alpha,
    tolower(trimws(SUPER_PATHWAY)) == "lipid"
  ) %>%
  dplyr::arrange(estimate)

cat(
  "Lipids with a significant interaction (p <", alpha, "):",
  nrow(sig_lipid_interaction),
  "\n"
)

if (nrow(sig_lipid_interaction) == 0) {
  stop("No lipids with a significant interaction (p < ", alpha, ").")
}

# Name column: PLOT_NAME if the annotation has it, otherwise CHEMICAL_NAME
name_col <- if ("PLOT_NAME" %in% colnames(sig_lipid_interaction)) {
  "PLOT_NAME"
} else {
  "CHEMICAL_NAME"
}

# Order of sub-pathways within each LIPID MAPS class (plot and legend)
SUB_PATHWAY_ORDER <- c(
  # Fatty acids (FA01)
  "Long Chain Saturated Fatty Acid",
  "Long Chain Monounsaturated Fatty Acid",
  "Long Chain Polyunsaturated Fatty Acid (n3 and n6)",
  "Fatty Acid, Monohydroxy",
  "Fatty Acid, Dicarboxylate",
  # Fatty esters & amides (FA07, FA08)
  "Fatty Acid Metabolism (Acyl Choline)",
  "Fatty Acid Metabolism (also BCAA Metabolism)",
  "Endocannabinoid",
  # Glycerophospholipids (GP)
  "Phosphatidylinositol (PI)",
  "Lysophospholipid",
  "Lysoplasmalogen",
  "Phospholipid Metabolism",
  # Sphingolipids (SP)
  "Sphingolipid Synthesis",
  "Ceramides",
  "Hexosylceramides (HCER)",
  # Sterols & steroids (ST01, ST02)
  "Sterol",
  "Pregnenolone Steroids",
  "Progestin Steroids",
  "Androgenic Steroids",
  # Bile acids (ST04)
  "Primary Bile Acid Metabolism",
  "Secondary Bile Acid Metabolism"
)

LIPID_LEVELS <- c(
  "Fatty acids", "Fatty esters & amides", "Glycerophospholipids",
  "Sphingolipids", "Sterols & steroids", "Bile acids"
)

plot_data <- sig_lipid_interaction %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    # Metabolon sub-pathways mapped to LIPID MAPS main classes (Fahy et al., 2005; 2009)
    LIPID_CATEGORY = dplyr::case_when(
      SUB_PATHWAY %in% c(
        "Long Chain Monounsaturated Fatty Acid",
        "Long Chain Polyunsaturated Fatty Acid (n3 and n6)",
        "Long Chain Saturated Fatty Acid",
        "Fatty Acid, Dicarboxylate",
        "Fatty Acid, Monohydroxy"
      ) ~ "Fatty acids",                                   
      SUB_PATHWAY %in% c(
        "Fatty Acid Metabolism (Acyl Choline)",
        "Fatty Acid Metabolism (also BCAA Metabolism)",
        "Endocannabinoid"
      ) ~ "Fatty esters & amides",                        
      SUB_PATHWAY %in% c(
        "Phosphatidylinositol (PI)",
        "Lysophospholipid",
        "Lysoplasmalogen",
        "Phospholipid Metabolism"
      ) ~ "Glycerophospholipids",                          
      SUB_PATHWAY %in% c(
        "Ceramides",
        "Hexosylceramides (HCER)",
        "Sphingolipid Synthesis"
      ) ~ "Sphingolipids",                                 
      SUB_PATHWAY %in% c(
        "Sterol",
        "Progestin Steroids",
        "Androgenic Steroids",
        "Pregnenolone Steroids"
      ) ~ "Sterols & steroids",                           
      SUB_PATHWAY %in% c(
        "Primary Bile Acid Metabolism",
        "Secondary Bile Acid Metabolism"
      ) ~ "Bile acids"                                     
    ),
    # Metabolite name without Metabolon annotation asterisks (* and **)
    metabolite = trimws(gsub("\\*", "", as.character(.data[[name_col]])))
  )

# Checks
unmapped <- plot_data %>%
  dplyr::filter(is.na(LIPID_CATEGORY) | !SUB_PATHWAY %in% SUB_PATHWAY_ORDER) %>%
  dplyr::distinct(SUB_PATHWAY)
if (nrow(unmapped) > 0) {
  print(unmapped)
  stop("Sub-pathway(s) missing from case_when() or SUB_PATHWAY_ORDER.")
}
if (anyDuplicated(plot_data$metabolite)) {
  stop("Duplicate metabolite names after removing asterisks: ",
       paste(unique(plot_data$metabolite[duplicated(plot_data$metabolite)]), collapse = ", "))
}

plot_data <- plot_data %>%
  # 95% CI from std.error using the t-distribution (Satterthwaite df, unadjusted)
  dplyr::mutate(
    t_crit    = qt(0.975, df = df),
    conf.low  = estimate - t_crit * std.error,
    conf.high = estimate + t_crit * std.error,
    LIPID_CATEGORY = factor(LIPID_CATEGORY, levels = LIPID_LEVELS),
    SUB_PATHWAY    = factor(SUB_PATHWAY, levels = SUB_PATHWAY_ORDER)
  ) %>%
  # Order: class, then sub-pathway (as in the legend), then effect size
  dplyr::arrange(LIPID_CATEGORY, SUB_PATHWAY, estimate) %>%
  dplyr::mutate(metabolite = factor(metabolite, levels = rev(unique(metabolite))))

# Legend labels: LIPID MAPS class with its sub-pathways (same order as the plot)
# Shorter sub-pathway names for the legend only (the data keep the full
# Metabolon names). Spell out SFA, MUFA, PUFA, FA and BCAA in the figure legend.
SUB_PATHWAY_SHORT <- c(
  "Long Chain Saturated Fatty Acid"                   = "Long-chain SFA",
  "Long Chain Monounsaturated Fatty Acid"             = "Long-chain MUFA",
  "Long Chain Polyunsaturated Fatty Acid (n3 and n6)" = "Long-chain PUFA (n3, n6)",
  "Fatty Acid, Monohydroxy"                           = "Monohydroxy FA",
  "Fatty Acid, Dicarboxylate"                         = "Dicarboxylic FA",
  "Fatty Acid Metabolism (Acyl Choline)"              = "Acyl cholines",
  "Fatty Acid Metabolism (also BCAA Metabolism)"      = "FA metabolism (BCAA)",
  "Endocannabinoid"                                   = "Endocannabinoids",
  "Phosphatidylinositol (PI)"                         = "Phosphatidylinositols",
  "Lysophospholipid"                                  = "Lysophospholipids",
  "Lysoplasmalogen"                                   = "Lysoplasmalogens",
  "Phospholipid Metabolism"                           = "Phospholipid metabolism",
  "Sphingolipid Synthesis"                            = "Sphingolipid synthesis",
  "Ceramides"                                         = "Ceramides",
  "Hexosylceramides (HCER)"                           = "Hexosylceramides",
  "Sterol"                                            = "Sterols",
  "Pregnenolone Steroids"                             = "Pregnenolone steroids",
  "Progestin Steroids"                                = "Progestin steroids",
  "Androgenic Steroids"                               = "Androgenic steroids",
  "Primary Bile Acid Metabolism"                      = "Primary bile acids",
  "Secondary Bile Acid Metabolism"                    = "Secondary bile acids"
)

legend_labels <- plot_data %>%
  dplyr::distinct(LIPID_CATEGORY, SUB_PATHWAY) %>%
  dplyr::arrange(LIPID_CATEGORY, SUB_PATHWAY) %>%
  dplyr::group_by(LIPID_CATEGORY) %>%
  dplyr::summarise(
    label = paste0(
      as.character(dplyr::first(LIPID_CATEGORY)), "\n",
      paste0("   • ", unname(SUB_PATHWAY_SHORT[as.character(SUB_PATHWAY)]),
             collapse = "\n")
    ),
    .groups = "drop"
  )
legend_labels <- setNames(legend_labels$label, as.character(legend_labels$LIPID_CATEGORY))


# ==================================================================
# PLOT
# ==================================================================

p_lipid_effects <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = estimate, y = metabolite, fill = LIPID_CATEGORY)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey50") +
  ggplot2::geom_col(width = 0.70) +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = conf.low, xmax = conf.high),
    width = 0.30, linewidth = 0.25, colour = "black"
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Fatty acids"           = "#08519C",
      "Fatty esters & amides" = "#6BAED6",
      "Glycerophospholipids"  = "#C994C7",
      "Sphingolipids"         = "#88419D",
      "Sterols & steroids"    = "#D95F02",
      "Bile acids"            = "#8C3F1F"
    ),
    labels = legend_labels,
    name = "Lipid class (LIPID MAPS)"
  ) +
  # Legend on the right, one column
  ggplot2::guides(
    fill = ggplot2::guide_legend(ncol = 1, title.position = "top")
  ) +
  ggplot2::labs(
    # Plain-language title, same wording as the volcano plot;
    # nominal selection (P < 0.05, unadjusted) is stated in the figure legend
    title = "Lipids with a different change in abundance\nHFrD vs LFrD",
    x = expression("Group × Visit interaction (log"[2]*" FC)"),
    y = NULL
  ) +
  # Same theme as the other figures (5–7 pt, Arial, 0.3 lines)
  theme_publication(legend = "right") +
  ggplot2::theme(
    axis.text.y = ggplot2::element_text(size = 5, colour = "black"),   # lipid names
    legend.title = ggplot2::element_text(face = "bold", size = 6, colour = "black"),
    legend.text  = ggplot2::element_text(size = 5, colour = "black"),
    legend.key.height    = grid::unit(6, "pt"),
    legend.key.width     = grid::unit(6, "pt"),
    legend.key.spacing.y = grid::unit(1, "pt"),
    legend.title.position = "top",
    panel.grid  = ggplot2::element_blank()
  ) +
  panel_title_theme

# Shorter arrows: the negative side of this axis is short
lipid_with_direction <- add_direction_inside(p_lipid_effects, arrow_frac = 0.05)

print(lipid_with_direction)

# ==================================================================
# DELTA CORRELATIONS (top 15 interaction lipids)
# ==================================================================

library(purrr)

# ==================================================================
# STEP 1: SELECT SIGNIFICANT INTERACTION LIPIDS
# Significant = unadjusted interaction p < alpha
# Lipids only (SUPER_PATHWAY == "Lipid")
# Keep the top N with the lowest interaction p-value
# ==================================================================

n_top <- 15

sig_interaction_all <- results_interaction %>%
  dplyr::filter(
    !is.na(p.value),
    p.value < alpha
  )

sig_interaction <- sig_interaction_all %>%
  dplyr::filter(
    tolower(trimws(SUPER_PATHWAY)) == "lipid"
  )

if (nrow(sig_interaction) == 0) {
  stop("No lipids with a significant interaction (p < ", alpha, ").")
}

cat(
  "STEP 1 - Significant interaction metabolites (p <", alpha, "):",
  nrow(sig_interaction_all),
  "| of which lipids:", nrow(sig_interaction),
  "| Keeping top", min(n_top, nrow(sig_interaction)), "lipids",
  "\n"
)

sig_interaction <- sig_interaction %>%
  dplyr::slice_min(
    p.value,
    n = n_top,
    with_ties = FALSE
  )

target_features <- sig_interaction$feature_id

available_features <- intersect(
  target_features,
  colnames(metabolomics_matrix_known)
)

cat(
  "STEP 1 - Significant interaction features available in matrix:",
  length(available_features),
  "\n"
)

# ==================================================================
# STEP 2: METABOLITE Δ ABUNDANCE
# Δ = FCT2 - FCT1
# ==================================================================

stopifnot(
  identical(
    sort(rownames(metabolomics_metadata_df)),
    sort(rownames(metabolomics_matrix_known))
  )
)

metadata_aligned <- metabolomics_metadata_df %>%
  tibble::rownames_to_column(
    "Sample_ID"
  )

mat_sub <- metabolomics_matrix_known[
  ,
  available_features,
  drop = FALSE
]

abundance_long <- as.data.frame(mat_sub) %>%
  tibble::rownames_to_column(
    "Sample_ID"
  ) %>%
  tidyr::pivot_longer(
    -Sample_ID,
    names_to = "feature_id",
    values_to = "abundance"
  ) %>%
  dplyr::left_join(
    metadata_aligned %>%
      dplyr::select(
        Sample_ID,
        Subject_ID,
        TIME_POINT
      ),
    by = "Sample_ID"
  )

delta_wide <- abundance_long %>%
  dplyr::select(
    feature_id,
    Subject_ID,
    TIME_POINT,
    abundance
  ) %>%
  tidyr::pivot_wider(
    names_from = TIME_POINT,
    values_from = abundance
  ) %>%
  dplyr::filter(
    !is.na(FCT1),
    !is.na(FCT2)
  ) %>%
  dplyr::mutate(
    delta_abundance = FCT2 - FCT1
  )

cat(
  "STEP 2 - Distinct features in delta_wide:",
  dplyr::n_distinct(
    delta_wide$feature_id
  ),
  "\n"
)

# ==================================================================
# STEP 3: CLINICAL VARIABLES FROM SOURCE DATA
# One row per participant: Subject_ID, Group, <variable>_FCT1, <variable>_FCT2
# ==================================================================

SOURCE_DATA_FILE <- "Source data Fig. 4.xlsx"

ERIE_metadata <- as.data.frame(
  readxl::read_excel(
    SOURCE_DATA_FILE,
    sheet = "clinical_variables"
  )
)
ERIE_metadata$Subject_ID <- as.character(ERIE_metadata$Subject_ID)

outcome_vars_delta <- c(
  "Fructose_Cmax_delta", "UA_AUC_delta", "CH4_AUC_delta",
  "HOMA-IR_delta", "AST_delta", "ALT_delta", "GGT_delta",
  "Triglycerides_delta", "Fibroscan_CAP_delta"
)
clinical_base_vars <- sub("_delta$", "", outcome_vars_delta)

# ==================================================================
# STEP 4: Δ CLINICAL VARIABLES  (log ratio: ln FCT2 - ln FCT1)
# Relative change, consistent with the log2 metabolite deltas
# ==================================================================

# NA if either value is <= 0 or missing
log_ratio <- function(fct2, fct1) {
  dplyr::if_else(
    !is.na(fct2) & !is.na(fct1) & fct2 > 0 & fct1 > 0,
    log(fct2) - log(fct1),
    NA_real_
  )
}

outcomes_delta_extended <- data.frame(Subject_ID = ERIE_metadata$Subject_ID)

for (v in clinical_base_vars) {
  outcomes_delta_extended[[paste0(v, "_delta")]] <- log_ratio(
    as.numeric(ERIE_metadata[[paste0(v, "_FCT2")]]),
    as.numeric(ERIE_metadata[[paste0(v, "_FCT1")]])
  )
}

# Check: number of participants with a delta per variable
print(
  outcomes_delta_extended %>%
    dplyr::summarise(dplyr::across(-Subject_ID, ~ sum(!is.na(.x))))
)

# ==================================================================
# STEP 5: MERGE METABOLITE Δ WITH OUTCOME Δ
# ==================================================================

corr_data_delta_ext <- delta_wide %>%
  dplyr::mutate(Subject_ID = as.character(Subject_ID)) %>%
  dplyr::left_join(outcomes_delta_extended, by = "Subject_ID")

cat("STEP 5 - Distinct features going into delta correlation:",
    dplyr::n_distinct(corr_data_delta_ext$feature_id), "\n")

# ==================================================================
# STEP 6: SPEARMAN CORRELATION FOR Δ (both diets pooled)
#
# BH-FDR per clinical variable, across the metabolites.
# Note: the diets are pooled.
# ==================================================================

MIN_N_COR <- 10   # minimum number of participants per correlation

run_correlations_delta <- function(data, outcome_var) {
  data %>%
    dplyr::filter(!is.na(delta_abundance), !is.na(.data[[outcome_var]])) %>%
    dplyr::group_by(feature_id) %>%
    dplyr::filter(dplyr::n() >= MIN_N_COR) %>%
    dplyr::summarise(
      n = dplyr::n(),
      estimate = suppressWarnings(
        cor(delta_abundance, .data[[outcome_var]], method = "spearman")
      ),
      p.value = suppressWarnings(
        cor.test(delta_abundance, .data[[outcome_var]],
                 method = "spearman", exact = FALSE)$p.value
      ),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      outcome = outcome_var,
      p_adj   = p.adjust(p.value, method = "BH")
    )
}

# ==================================================================
# STEP 7: RUN CORRELATIONS
# ==================================================================

outcome_vars_delta_present <- intersect(outcome_vars_delta, colnames(corr_data_delta_ext))
missing_vars_delta <- setdiff(outcome_vars_delta, outcome_vars_delta_present)

if (length(missing_vars_delta) > 0) {
  cat("\nWARNING - delta outcome columns not found, skipped:\n")
  print(missing_vars_delta)
}

all_correlations_delta <- purrr::map_dfr(
  outcome_vars_delta_present,
  ~ run_correlations_delta(corr_data_delta_ext, .x)
)

correlation_results_delta_full <- all_correlations_delta %>%
  dplyr::left_join(
    sig_interaction %>%
      dplyr::select(feature_id, CHEMICAL_NAME, SUPER_PATHWAY, SUB_PATHWAY),
    by = "feature_id"
  ) %>%
  dplyr::arrange(outcome, p_adj)

cat("STEP 7 - Distinct features in final delta correlation results:",
    dplyr::n_distinct(correlation_results_delta_full$feature_id), "\n")

# ================================================================
# STEP 8: PREPARE DELTA HEATMAP DATA
# ================================================================

clinical_labels <- c(
  "Fructose_Cmax_delta" = "Fructose Cmax",
  "UA_AUC_delta"        = "Uric acid AUC",
  "CH4_AUC_delta"       = "CH4 AUC",
  "HOMA-IR_delta"       = "HOMA-IR",
  "AST_delta"           = "AST",
  "ALT_delta"           = "ALT",
  "GGT_delta"           = "GGT",
  "Triglycerides_delta" = "Triglycerides",
  "Fibroscan_CAP_delta" = "VCTE CAP"
)

# Clinical variable order: same order as outcome_vars_delta
clinical_order <- unname(clinical_labels[outcome_vars_delta])

heatmap_data_delta <- correlation_results_delta_full %>%
  dplyr::mutate(
    label = dplyr::if_else(
      !is.na(CHEMICAL_NAME) & CHEMICAL_NAME != "",
      gsub("\\*$", "", CHEMICAL_NAME),
      gsub("\\*$", "", feature_id)
    ),
    outcome_label = unname(clinical_labels[outcome]),
    sig_label = dplyr::case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ ""
    )
  )

# Same name for different features -> add feature_id to keep them apart
dup_names <- heatmap_data_delta %>%
  dplyr::distinct(feature_id, label) %>%
  dplyr::filter(duplicated(label) | duplicated(label, fromLast = TRUE)) %>%
  dplyr::pull(label)

heatmap_data_delta <- heatmap_data_delta %>%
  dplyr::mutate(
    label = dplyr::if_else(label %in% dup_names,
                           paste0(label, " (", feature_id, ")"), label)
  )

# ================================================================
# STEP 9: CLUSTER METABOLITES (on the delta correlations)
# ================================================================

wide_for_clust <- heatmap_data_delta %>%
  dplyr::select(label, outcome_label, estimate) %>%
  tidyr::pivot_wider(names_from = outcome_label, values_from = estimate) %>%
  tibble::column_to_rownames("label")

wide_for_clust[is.na(wide_for_clust)] <- 0

# hclust needs at least 2 metabolites
metabolite_order <- if (nrow(wide_for_clust) >= 2) {
  clust <- hclust(dist(wide_for_clust))
  clust$labels[clust$order]
} else {
  rownames(wide_for_clust)
}

heatmap_data_delta <- heatmap_data_delta %>%
  dplyr::mutate(
    outcome_label = factor(outcome_label, levels = clinical_order),
    label         = factor(label, levels = metabolite_order)
  )

# x-axis labels with subscripts (Cmax, CH4); data keep the plain names
clinical_axis_labels <- function(x) {
  x <- as.character(x)
  out <- dplyr::case_when(
    x == "Fructose Cmax" ~ "Fructose~C[max]",
    x == "CH4 AUC"       ~ "CH[4]~AUC",
    TRUE                 ~ paste0("'", x, "'")
  )
  parse(text = out)
}

# ================================================================
# STEP 10: DELTA HEATMAP
# Styling: theme_publication() (5–7 pt, Arial), same as the other figures
# ================================================================

p_delta <- ggplot2::ggplot(
  heatmap_data_delta,
  ggplot2::aes(x = outcome_label, y = label, fill = estimate)
) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
  ggplot2::geom_text(
    ggplot2::aes(label = sig_label),
    colour = "black",
    size = 7 / ggplot2::.pt,
    vjust = 0.75,
    family = "Arial"
  ) +
  ggplot2::scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, 0, 1),
    name = expression(rho)   # "Spearman" goes in the figure legend
  ) +
  ggplot2::scale_x_discrete(labels = clinical_axis_labels, expand = c(0, 0)) +
  ggplot2::scale_y_discrete(expand = c(0, 0)) +
  ggplot2::guides(
    fill = ggplot2::guide_colourbar(
      title.position = "left",
      title.vjust = 0.9,
      # Bar size set in the guide: in ggplot2 >= 3.5 the theme length is x5
      theme = ggplot2::theme(
        legend.key.width  = grid::unit(60, "pt"),   # ~21 mm
        legend.key.height = grid::unit(3.5, "pt")
      )
    )
  ) +
  ggplot2::labs(
    title = "Changes in metabolites vs clinical variables",
    x = NULL,   # units in figure legend: metabolites log2 FC,
    y = NULL    # clinical variables log ratio
  ) +
  theme_publication(legend = "bottom") +
  ggplot2::theme(
    plot.title.position = "panel",
    plot.title  = ggplot2::element_text(hjust = 1),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1,
                                        size = 5, colour = "black"),
    axis.text.y = ggplot2::element_text(size = 5, colour = "black"),
    axis.line   = ggplot2::element_blank(),
    axis.ticks  = ggplot2::element_blank(),
    legend.title = ggplot2::element_text(size = 6, colour = "black"),
    legend.direction     = "horizontal",
    legend.justification = "center",
    legend.box.spacing   = grid::unit(1, "pt"),
    legend.margin        = ggplot2::margin(0, 0, 0, 0)
  )

print(p_delta)

# ================================================================
# STEP 11: SOURCE DATA EXPORT
# Tab 1: clinical_variables (as read in STEP 3)
# Tab 2: heatmap_values (values behind the heatmap)
# ================================================================

heatmap_values <- heatmap_data_delta %>%
  dplyr::arrange(dplyr::desc(label), outcome_label) %>%   # top-to-bottom as in the figure
  dplyr::transmute(
    Metabolite        = as.character(label),
    feature_id,
    Clinical_variable = as.character(outcome_label),
    n,
    Spearman_rho      = estimate,
    P                 = p.value,
    P_adj_BH          = p_adj
  )

writexl::write_xlsx(
  list(
    clinical_variables = ERIE_metadata,
    heatmap_values     = heatmap_values
  ),
  SOURCE_DATA_FILE
)

# ==================================================================
# ==================================================================
# SELECTED CERAMIDE: CHANGE FROM BASELINE PER DIET 
# Chosen because of its delta correlations
#
# Goal: show that the Group × Visit interaction is NOT driven by a
# decrease, i.e. that the ceramide goes UP on HFD.

# ==================================================================
# ==================================================================

GROUP_LEVELS <- c("Low-fructose diet", "High-fructose diet")

# Dark diet colours (post-intervention colours of the other boxplots):
# group mean ± 95% CI
GROUP_COLOURS <- c(
  "Low-fructose diet"  = "#873027",
  "High-fructose diet" = "#224B63"
)

# individual participants
GROUP_COLOURS_LIGHT <- c(
  "Low-fructose diet"  = "#873027",
  "High-fructose diet" =  "#224B63"
)

GROUP_SHORT <- c(
  "Low-fructose diet"  = "LFrD",
  "High-fructose diet" = "HFrD"
)

#--------------------------------------------------
# P label as plotmath text (same rule as the other boxplots):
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


# ==================================================================
# STEP 1: SELECT CERAMIDE (feature 100015755)
# ==================================================================

selected_metabolite <- "100015755"

stopifnot(
  exists("metabolomics_long"),
  exists("results_interaction")
)


# ==================================================================
# STEP 2: CERAMIDE NAME
# ==================================================================

metabolite_annotation <- results_interaction %>%
  dplyr::filter(feature_id == selected_metabolite) %>%
  dplyr::select(feature_id, CHEMICAL_NAME) %>%
  dplyr::distinct()

if (nrow(metabolite_annotation) == 0) {
  stop("Feature ", selected_metabolite, " not found in results_interaction.")
}

metabolite_name <- gsub("\\*$", "", metabolite_annotation$CHEMICAL_NAME[1])


# ==================================================================
# STEP 3: CERAMIDE DATA
# ==================================================================

selected_data <- metabolomics_long %>%
  dplyr::filter(
    feature_id == selected_metabolite,
    TIME_POINT %in% c("FCT1", "FCT2")
  ) %>%
  dplyr::mutate(
    TIME_POINT = factor(as.character(TIME_POINT), levels = c("FCT1", "FCT2")),
    Group      = factor(as.character(Group), levels = GROUP_LEVELS),
    Subject_ID = factor(Subject_ID)
  )

cat(
  "STEP 3 - Ceramide samples:", nrow(selected_data),
  "| participants:", dplyr::n_distinct(selected_data$Subject_ID),
  "\n"
)

if (nrow(selected_data) == 0) {
  stop("No abundance data for feature ", selected_metabolite,
       " in metabolomics_long (was it removed as UNNAMED?).")
}


# ==================================================================
# STEP 4: LMM ESTIMATES
#   Same model as the interaction analysis, for this ceramide only:
#   abundance ~ Group * TIME_POINT + (1 | Subject_ID)
# ==================================================================

interaction_result <- results_interaction %>%
  dplyr::filter(feature_id == selected_metabolite) %>%
  dplyr::select(feature_id, CHEMICAL_NAME, estimate, p.value, p_adj)

print(interaction_result)

ceramide_model <- lmerTest::lmer(
  abundance ~ Group * TIME_POINT + (1 | Subject_ID),
  data = selected_data,
  REML = TRUE
)

# Change within each diet (post - baseline) with 95% CI and P
# -> plotted as mean ± CI; the numbers are for the results text
within_change <- emmeans::emmeans(
  ceramide_model,
  ~ TIME_POINT | Group,
  lmer.df = "satterthwaite"
) %>%
  emmeans::contrast(method = "revpairwise") %>%   # FCT2 - FCT1
  summary(infer = c(TRUE, TRUE)) %>%
  as.data.frame() %>%
  dplyr::transmute(
    Group     = factor(as.character(Group), levels = GROUP_LEVELS),
    change    = estimate,
    conf.low  = lower.CL,
    conf.high = upper.CL,
    p.value
  )

cat("\nSTEP 4 - Change from baseline per diet (log2 FC, for the text):\n")
print(within_change)


# ==================================================================
# STEP 5: CHANGE PER PARTICIPANT
# ==================================================================

ceramide_delta <- selected_data %>%
  dplyr::select(Subject_ID, Group, TIME_POINT, abundance) %>%
  tidyr::pivot_wider(
    names_from = TIME_POINT,
    values_from = abundance
  ) %>%
  dplyr::filter(!is.na(FCT1), !is.na(FCT2)) %>%
  dplyr::mutate(delta = FCT2 - FCT1)

n_by_group <- ceramide_delta %>%
  dplyr::count(Group, .drop = FALSE)

cat(
  "STEP 5 - Participants with both visits:",
  paste0(GROUP_SHORT[as.character(n_by_group$Group)], " n = ", n_by_group$n,
         collapse = ", "),
  "\n"
)

# x labels with n, same style as the other boxplots
x_labs <- setNames(
  paste0(GROUP_SHORT[as.character(n_by_group$Group)], "\n(n = ", n_by_group$n, ")"),
  as.character(n_by_group$Group)
)


# ==================================================================
# STEP 6: PLOT (panel f)
# ==================================================================

set.seed(42)   # same jitter every run

p_ceramide <- ggplot2::ggplot(
  ceramide_delta,
  ggplot2::aes(x = Group, y = delta)
) +
  # No change
  ggplot2::geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.25,
    colour = "grey50"
  ) +
  # Individual participants: light diet colour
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
  # LMM estimate of the change ± 95% CI: dark diet colour, next to the points
  ggplot2::geom_errorbar(
    data = within_change,
    ggplot2::aes(x = Group, ymin = conf.low, ymax = conf.high),
    inherit.aes = FALSE,
    width = 0.08,
    linewidth = 0.3,     # thin, like the other error bars (0.25–0.3)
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
    label = p_plotmath(interaction_result$p.value[1], prefix = "Interaction"),
    parse = TRUE,
    vjust = 1.2,
    size = 5 / .pt,
    family = "Arial"
  ) +
  # Wider outer margins pull the two groups closer together, so the
  # panel has less empty space in the middle
  ggplot2::scale_x_discrete(
    labels = x_labs,
    expand = ggplot2::expansion(add = 0.9)
  ) +
  # Room above the points for the P label
  ggplot2::scale_y_continuous(
    expand = ggplot2::expansion(mult = c(0.05, 0.15))
  ) +
  ggplot2::labs(
    # Title on one line
    title = gsub("_", " ", metabolite_name),
    x = NULL,
    y = expression("Change from baseline (log"[2]*" FC)")
  ) +
  # Same theme as the other figures (5–7 pt, Arial, 0.3 lines)
  theme_publication(legend = "none") +
  ggplot2::coord_cartesian(clip = "off")

print(p_ceramide)

