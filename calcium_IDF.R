# ============================================================
# IDF-weighted calcium module scoring used in this study
# Reference implementation GSE202011
# Author Caio Santos Bonilha
# ============================================================
#
# Study
# Psoriatic calcium-defined niche states define an epidermal axis
# of clinical disease burden
#
# The workflow begins with the prepared GSE202011 Seurat object
# loaded as obj. Its Spatial assay supplies log-normalised RNA
# expression through the data layer.
#
# Required harmonised metadata
#   orig.ident   Tissue-section identifier for each spot
#   status_use   HC, PsO NL, PsO L, PsA NL or PsA L
#   Region2      dermis or epidermis
#
# Spatial scoring functions accept a gene-by-observation matrix.
# Complete calcium, inflammatory, immune and barrier gene lists
# are embedded below. The separate count-based PBMC functions
# preserve the scoring procedure used in the CITE-seq analysis.
#
# Run the complete reference workflow with
#   source("calcium_IDF.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(tidyr)
})

## ========================= COMPLETE MODULE DEFINITIONS =========================

calcium_module_definitions <- list(
  calcium_entry_score = c(
    "ORAI1", "ORAI2", "ORAI3", "TRPC1", "TRPC3", "TRPC4",
    "TRPC5", "TRPC6", "TRPV1", "TRPV2", "TRPV3", "TRPV4",
    "TRPM2", "TRPM4", "TRPM7", "PIEZO1", "PIEZO2", "CACNA1C",
    "CACNA1D", "CACNA1H", "CACNA2D1", "CACNB2", "CACNG4"
  ),
  calcium_store_score = c(
    "STIM1", "STIM2", "ITPR1", "ITPR2", "ITPR3", "RYR1",
    "RYR2", "RYR3"
  ),
  calcium_clear_score = c(
    "ATP2A1", "ATP2A2", "ATP2A3", "ATP2B1", "ATP2B2", "ATP2B3",
    "ATP2B4", "SLC8A1", "SLC8A2", "SLC8A3", "SLC24A1", "SLC24A2",
    "SLC24A3", "SLC24A4", "SLC24A5", "MCU", "MICU1", "MICU2",
    "SLC25A4", "SLC25A5"
  ),
  calcium_buffer_score = c(
    "CALM1", "CALM2", "CALM3", "CALB1", "CALB2", "CALML3",
    "CALML5", "S100G", "ANXA1", "ANXA2", "ANXA5", "ANXA6",
    "ANXA7", "CABP1", "CABP4", "CHP1", "CHP2", "CALR",
    "CANX"
  ),
  calcium_handling_score = c(
    "ORAI1", "ORAI2", "ORAI3", "TRPC1", "TRPC3", "TRPC4",
    "TRPC5", "TRPC6", "TRPV1", "TRPV2", "TRPV3", "TRPV4",
    "TRPM2", "TRPM4", "TRPM7", "PIEZO1", "PIEZO2", "CACNA1C",
    "CACNA1D", "CACNA1H", "CACNA2D1", "CACNB2", "CACNG4", "STIM1",
    "STIM2", "ITPR1", "ITPR2", "ITPR3", "RYR1", "RYR2",
    "RYR3", "ATP2A1", "ATP2A2", "ATP2A3", "ATP2B1", "ATP2B2",
    "ATP2B3", "ATP2B4", "SLC8A1", "SLC8A2", "SLC8A3", "SLC24A1",
    "SLC24A2", "SLC24A3", "SLC24A4", "SLC24A5", "MCU", "MICU1",
    "MICU2", "SLC25A4", "SLC25A5", "CALM1", "CALM2", "CALM3",
    "CALB1", "CALB2", "CALML3", "CALML5", "S100G", "ANXA1",
    "ANXA2", "ANXA5", "ANXA6", "ANXA7", "CABP1", "CABP4",
    "CHP1", "CHP2", "CALR", "CANX"
  ),
  calcium_diff_score = c(
    "IVL", "LOR", "FLG", "FLG2", "TGM1", "TGM3",
    "KRT1", "KRT10", "KRT2", "KRTDAP", "CASP14", "CDSN",
    "DSG1", "DSC1", "PKP1", "SPINK5"
  ),
  calcium_resp_score = c(
    "PPP2CA", "PPP2CB", "PPP2CC", "PPP3R1", "PPP3R2", "NFATC1",
    "NFATC2", "NFATC3", "NFATC4", "RCAN1", "RCAN2", "RCAN3",
    "CAMK1", "CAMK2A", "CAMK2B", "CAMK2D", "CAMK2G", "CAMK4",
    "CREB1"
  ),
  inflam_output_score = c(
    "IL36A", "IL36B", "IL36G", "CXCL1", "CXCL2", "CXCL3",
    "CXCL8", "CCL20", "S100A7", "S100A8", "S100A9", "S100A12",
    "DEFB4A", "LCN2", "TNFAIP3", "NFKBIA", "NFKBIZ", "IL1B",
    "TNF", "STAT3", "SOCS3"
  ),
  KC_AMP_Stress = c(
    "KRT16", "KRT6A", "KRT6B", "KRT6C", "SPRR2A", "SPRR2B",
    "SPRR2D", "SPRR2E", "SPRR2G", "CRCT1", "WFDC5", "WFDC12"
  ),
  IL17_Response_Strict = c(
    "IL17RA", "IL17RC", "TRAF3IP2", "NFKBIZ", "TNFAIP3", "IL36G",
    "CCL20", "DEFB4A"
  ),
  TNF_NFkB_Strict = c(
    "TNFAIP3", "NFKBIA", "NFKBIZ", "RELA", "NFKB1", "BIRC3",
    "TNIP1", "TNIP2", "ICAM1"
  ),
  APC_Maturation_Strict = c(
    "CD80", "CD86", "CD40", "CD83", "LAMP3", "CCR7",
    "FSCN1"
  ),
  Tcell_Activation_Strict = c(
    "CD69", "IL2RA", "TNFRSF4", "TNFRSF9", "ICOS", "CD40LG"
  ),
  Antibody_Plasma = c(
    "PRDM1", "XBP1", "IRF4", "MZB1", "JCHAIN", "SDC1",
    "TNFRSF17", "SLAMF7", "DERL3", "FKBP11", "TXNDC5", "IGHM",
    "IGHG1", "IGHG3", "IGHA1", "IGKC", "IGLC1", "IGLC2",
    "IGLC3"
  ),
  KC_Epidermal_Barrier_Core_score = c(
    "KRT1", "KRT10", "KRT2", "KRTDAP", "FLG", "FLG2",
    "LOR", "IVL", "TGM1", "TGM3", "CASP14", "CDSN",
    "DSG1", "DSC1", "PKP1", "SPINK5", "CSTA", "CLDN1",
    "ALOX12B", "ALOXE3", "ABCA12", "ELOVL4", "PNPLA1", "CERS3",
    "UGCG"
  )
)

## ========================= MATRIX VALIDATION =========================

.calcium_check_matrix <- function(expression_matrix) {
  if (!(is.matrix(expression_matrix) || inherits(expression_matrix, "Matrix"))) {
    stop("Supply a gene-by-observation matrix or Matrix object.")
  }
  if (nrow(expression_matrix) < 1L || ncol(expression_matrix) < 1L) {
    stop("The expression matrix must contain genes and observations.")
  }
  if (is.null(rownames(expression_matrix)) || is.null(colnames(expression_matrix))) {
    stop("Gene symbols and observation identifiers are required as dimnames.")
  }
  if (anyNA(rownames(expression_matrix)) || anyNA(colnames(expression_matrix)) ||
      anyDuplicated(rownames(expression_matrix)) ||
      anyDuplicated(colnames(expression_matrix))) {
    stop("Dimnames must be unique and complete.")
  }
  invisible(TRUE)
}

## ========================= SPATIAL EXPRESSION RESCALING =========================

calcium_scale01 <- function(v) {
  v[!is.finite(v)] <- NA_real_
  nz <- v[v > 0 & is.finite(v)]
  if (!length(nz)) return(rep(0, length(v)))
  lo <- suppressWarnings(stats::quantile(v, probs = 0.01, na.rm = TRUE))
  hi <- suppressWarnings(stats::quantile(v, probs = 0.99, na.rm = TRUE))
  if (!is.finite(hi) || !is.finite(lo) || hi <= lo) {
    lo <- 0
    hi <- max(nz, na.rm = TRUE)
  }
  v <- pmin(pmax(v, lo), hi)
  rng <- hi - lo
  if (!is.finite(rng) || rng <= 0) return(ifelse(v > 0, 1, 0))
  (v - lo) / rng
}

## ========================= SPATIAL IDF WEIGHTS =========================

calculate_calcium_idf <- function(expression_matrix) {
  .calcium_check_matrix(expression_matrix)
  detection_count <- Matrix::rowSums(expression_matrix > 0, na.rm = TRUE)
  observation_count <- ncol(expression_matrix)
  weights <- log((observation_count + 1) / (detection_count + 1)) + 1
  weights[!is.finite(weights)] <- 1
  names(weights) <- rownames(expression_matrix)
  weights
}

## ========================= SPATIAL MODULE SCORES =========================

score_calcium_module <- function(expression_matrix, module_genes, idf_weights) {
  present <- intersect(module_genes, rownames(expression_matrix))
  if (!length(present)) {
    return(stats::setNames(rep(0, ncol(expression_matrix)), colnames(expression_matrix)))
  }
  weights <- idf_weights[present]
  weights[!is.finite(weights)] <- 1
  weighted_expression <- vapply(
    present,
    function(gene) {
      calcium_scale01(as.numeric(expression_matrix[gene, , drop = TRUE])) *
        weights[[gene]]
    },
    FUN.VALUE = numeric(ncol(expression_matrix))
  )
  weighted_expression <- matrix(
    weighted_expression, nrow = ncol(expression_matrix), ncol = length(present)
  )
  denominator <- sum(weights, na.rm = TRUE)
  if (!is.finite(denominator) || denominator <= 0) {
    denominator <- ncol(weighted_expression)
  }
  score <- rowSums(weighted_expression, na.rm = TRUE) / denominator
  stats::setNames(score, colnames(expression_matrix))
}

score_calcium_modules <- function(
    expression_matrix, module_definitions = calcium_module_definitions
) {
  weights <- calculate_calcium_idf(expression_matrix)
  scores <- lapply(
    module_definitions,
    function(module_genes) score_calcium_module(
      expression_matrix, module_genes, weights
    )
  )
  scores <- do.call(cbind, scores)
  rownames(scores) <- colnames(expression_matrix)
  colnames(scores) <- names(module_definitions)
  coverage <- data.frame(
    module = names(module_definitions),
    genes_defined = vapply(module_definitions, length, integer(1)),
    genes_present = vapply(
      module_definitions,
      function(g) length(intersect(g, rownames(expression_matrix))),
      integer(1)
    ),
    missing_genes = vapply(
      module_definitions,
      function(g) paste(setdiff(g, rownames(expression_matrix)), collapse = ", "),
      character(1)
    ),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  list(idf_weights = weights, module_scores = scores, module_coverage = coverage)
}

## ========================= CALCIUM DERIVED READOUTS =========================

derive_calcium_readouts <- function(module_scores, pseudocount = 0.01) {
  if (length(pseudocount) != 1L || !is.finite(pseudocount) || pseudocount <= 0) {
    stop("Supply one positive finite pseudocount.")
  }
  entry_storage <- rowMeans(
    module_scores[, c("calcium_entry_score", "calcium_store_score"), drop = FALSE],
    na.rm = TRUE
  )
  clear_buffer <- rowMeans(
    module_scores[, c("calcium_clear_score", "calcium_buffer_score"), drop = FALSE],
    na.rm = TRUE
  )
  data.frame(
    calcium_entry_storage_score = entry_storage,
    calcium_clear_buffer_score = clear_buffer,
    calcium_excitability_balance = entry_storage - clear_buffer,
    calcium_excitability_ratio = ifelse(
      is.finite(clear_buffer) & clear_buffer > 0,
      entry_storage / clear_buffer, NA_real_
    ),
    calcium_excitability_log2ratio = log2(
      (entry_storage + pseudocount) / (clear_buffer + pseudocount)
    ),
    calcium_axis_score = as.numeric(scale(entry_storage)) -
      as.numeric(scale(clear_buffer)),
    row.names = rownames(module_scores)
  )
}

## ========================= SPATIAL NICHE CLASSIFICATION =========================

classify_calcium_niches <- function(
    calcium_score, inflammatory_score, reference_index,
    calcium_quantile = 0.75, inflammatory_quantile = 0.75
) {
  if (length(calcium_score) != length(inflammatory_score)) {
    stop("The two scores must describe the same observations.")
  }
  probabilities <- c(calcium_quantile, inflammatory_quantile)
  if (length(probabilities) != 2L || any(!is.finite(probabilities)) ||
      any(probabilities <= 0 | probabilities >= 1)) {
    stop("Supply quantiles strictly between zero and one.")
  }
  if (!length(reference_index) || anyNA(reference_index) ||
      any(reference_index < 1 | reference_index > length(calcium_score))) {
    stop("Supply valid indices of lesional psoriatic reference spots.")
  }
  calcium_threshold <- as.numeric(stats::quantile(
    calcium_score[reference_index], probs = calcium_quantile, na.rm = TRUE
  ))
  inflammatory_threshold <- as.numeric(stats::quantile(
    inflammatory_score[reference_index], probs = inflammatory_quantile, na.rm = TRUE
  ))
  if (any(!is.finite(c(calcium_threshold, inflammatory_threshold)))) {
    stop("Reference thresholds must be finite.")
  }
  calcium_high <- calcium_score >= calcium_threshold
  inflammatory_high <- inflammatory_score >= inflammatory_threshold
  state <- dplyr::case_when(
    calcium_high & inflammatory_high ~ "Calcium-inflammatory",
    !calcium_high & inflammatory_high ~ "Inflammatory-bypass",
    calcium_high & !inflammatory_high ~ "Calcium-primed",
    TRUE ~ "Calcium-quiescent"
  )
  state <- factor(state, levels = c(
    "Calcium-inflammatory", "Inflammatory-bypass",
    "Calcium-primed", "Calcium-quiescent"
  ))
  names(state) <- names(calcium_score)
  list(
    niche_state = state,
    thresholds = data.frame(
      reference_group = "Ps L",
      calcium_quantile = calcium_quantile,
      inflammatory_quantile = inflammatory_quantile,
      calcium_threshold = calcium_threshold,
      inflammatory_threshold = inflammatory_threshold
    )
  )
}

## ========================= PBMC COUNT-BASED SCORER =========================
# This is the distinct count-based procedure in CITE-seq.R.
# Input columns correspond to the prepared CD45-positive RNA cell universe.
# Retain NA for a gene unavailable in a particular source RNA layer.

score_calcium_pbmc_module <- function(count_matrix, module_genes) {
  .calcium_check_matrix(count_matrix)
  cells <- colnames(count_matrix)
  output <- stats::setNames(rep(NA_real_, length(cells)), cells)
  present <- intersect(module_genes, rownames(count_matrix))
  weighted_genes <- list()
  observation_count <- length(cells)
  for (gene in present) {
    counts <- as.numeric(count_matrix[gene, , drop = TRUE])
    if (all(is.na(counts))) next
    if (any(counts < 0, na.rm = TRUE)) stop("RNA counts must be nonnegative.")
    transformed <- log1p(counts)
    limits <- stats::quantile(
      transformed, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE
    )
    if (!all(is.finite(limits)) || limits[2] <= limits[1]) next
    clipped <- pmin(pmax(transformed, limits[1]), limits[2])
    scaled <- (clipped - limits[1]) / (limits[2] - limits[1])
    detected <- sum(counts > 0 & !is.na(counts))
    if (detected <= 0) next
    weight <- log(1 + observation_count / detected)
    weighted_genes[[gene]] <- scaled * weight
  }
  if (!length(weighted_genes)) return(output)
  values <- do.call(rbind, weighted_genes)
  output[] <- colMeans(values, na.rm = TRUE)
  output
}

## ========================= PBMC LINEAGE-SPECIFIC CLASSIFICATION =========================

classify_calcium_pbmc <- function(
    cell_table, calcium_quantile = 0.75, inflammatory_quantile = 0.75
) {
  required <- c(
    "cell", "donor_id", "disease_norm", "lineage",
    "calcium_score", "inflam_score"
  )
  if (!all(required %in% names(cell_table))) {
    stop("The PBMC table must contain the documented cell and score fields.")
  }
  if (anyDuplicated(cell_table$cell)) stop("Cell identifiers must be unique.")
  probabilities <- c(calcium_quantile, inflammatory_quantile)
  if (length(probabilities) != 2L || any(!is.finite(probabilities)) ||
      any(probabilities <= 0 | probabilities >= 1)) {
    stop("Supply quantiles strictly between zero and one.")
  }
  cell_table <- as.data.frame(cell_table, stringsAsFactors = FALSE)
  allowed_lineages <- c("CD4 T cells", "CD8 T cells", "B cells", "cDCs", "Monocytes")
  keep <- !is.na(cell_table$donor_id) &
    cell_table$disease_norm %in% c("HC", "PsO", "PsA") &
    cell_table$lineage %in% allowed_lineages &
    is.finite(cell_table$calcium_score) & is.finite(cell_table$inflam_score)
  cell_table <- cell_table[keep, , drop = FALSE]
  if (!nrow(cell_table)) stop("The prepared PBMC table has no eligible cells.")
  cell_table$calcium_thr <- NA_real_
  cell_table$inflam_thr <- NA_real_
  threshold_rows <- list()
  for (lineage_name in unique(as.character(cell_table$lineage))) {
    rows <- which(as.character(cell_table$lineage) == lineage_name)
    reference <- rows[cell_table$disease_norm[rows] %in% c("PsO", "PsA")]
    reference_label <- "PsO and PsA"
    if (!length(reference)) {
      reference <- rows
      reference_label <- "All eligible cells in lineage"
    }
    ca <- as.numeric(stats::quantile(
      cell_table$calcium_score[reference],
      probs = calcium_quantile, na.rm = TRUE
    ))
    infl <- as.numeric(stats::quantile(
      cell_table$inflam_score[reference],
      probs = inflammatory_quantile, na.rm = TRUE
    ))
    cell_table$calcium_thr[rows] <- ca
    cell_table$inflam_thr[rows] <- infl
    threshold_rows[[lineage_name]] <- data.frame(
      lineage = lineage_name, reference_group = reference_label,
      calcium_quantile = calcium_quantile,
      inflammatory_quantile = inflammatory_quantile,
      calcium_threshold = ca, inflammatory_threshold = infl,
      stringsAsFactors = FALSE
    )
  }
  ca_high <- cell_table$calcium_score >= cell_table$calcium_thr
  infl_high <- cell_table$inflam_score >= cell_table$inflam_thr
  cell_table$calcium_state <- factor(
    ifelse(ca_high & infl_high, "Calcium-coupled",
           ifelse(!ca_high & infl_high, "Bypass", "Other")),
    levels = c("Calcium-coupled", "Bypass", "Other")
  )
  donor_summary <- cell_table %>%
    dplyr::group_by(donor_id, disease_norm, lineage) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_calcium_coupled = sum(calcium_state == "Calcium-coupled", na.rm = TRUE),
      n_bypass = sum(calcium_state == "Bypass", na.rm = TRUE),
      pct_calcium_coupled = 100 * mean(calcium_state == "Calcium-coupled", na.rm = TRUE),
      pct_bypass = 100 * mean(calcium_state == "Bypass", na.rm = TRUE),
      .groups = "drop"
    )
  list(
    cell_results = cell_table,
    thresholds = dplyr::bind_rows(threshold_rows),
    donor_summary = donor_summary
  )
}

# ============================================================
# GSE202011 reference workflow
# ============================================================

run_calcium_spatial_reference <- function(
    obj, calcium_quantile = 0.75, inflammatory_quantile = 0.75,
    ratio_pseudocount = 0.01
) {
  if (!inherits(obj, "Seurat")) stop("Supply a prepared Seurat object.")
  if (!"Spatial" %in% names(obj@assays)) stop("A Spatial assay is required.")
  fields <- c("orig.ident", "status_use", "Region2")
  if (!all(fields %in% names(obj@meta.data))) {
    stop("Required metadata fields are orig.ident, status_use and Region2.")
  }
  expression_matrix <- Seurat::GetAssayData(
    obj, assay = "Spatial", layer = "data"
  )
  scoring <- score_calcium_modules(expression_matrix)
  module_scores <- scoring$module_scores
  derived <- derive_calcium_readouts(module_scores, ratio_pseudocount)
  ids <- colnames(expression_matrix)
  metadata <- obj@meta.data[ids, , drop = FALSE]
  spot_metadata <- tibble::tibble(
    spot_id = ids,
    sample = as.character(metadata$orig.ident),
    status_use = as.character(metadata$status_use),
    layer = factor(as.character(metadata$Region2), levels = c("dermis", "epidermis"))
  ) %>%
    dplyr::mutate(
      condition = dplyr::case_when(
        status_use %in% c("PsO NL", "PsA NL") ~ "Ps NL",
        status_use %in% c("PsO L", "PsA L") ~ "Ps L",
        status_use == "HC" ~ "HC",
        TRUE ~ NA_character_
      ),
      condition = factor(condition, levels = c("HC", "Ps NL", "Ps L"))
    )
  reference_index <- which(
    as.character(spot_metadata$condition) == "Ps L" &
      !is.na(spot_metadata$layer)
  )
  classification <- classify_calcium_niches(
    calcium_score = module_scores[, "calcium_handling_score"],
    inflammatory_score = module_scores[, "inflam_output_score"],
    reference_index = reference_index,
    calcium_quantile = calcium_quantile,
    inflammatory_quantile = inflammatory_quantile
  )
  spot_results <- dplyr::bind_cols(
    spot_metadata,
    tibble::as_tibble(module_scores),
    tibble::as_tibble(derived)
  )
  spot_results$calcium_niche_state <- classification$niche_state
  observed <- spot_results %>%
    dplyr::filter(!is.na(sample), !is.na(condition), !is.na(layer))
  denominator <- observed %>%
    dplyr::count(sample, condition, layer, name = "total_spots")
  numerator <- observed %>%
    dplyr::count(sample, condition, layer, calcium_niche_state, name = "number_of_spots")
  grid <- tidyr::expand_grid(
    dplyr::distinct(observed, sample, condition, layer),
    calcium_niche_state = factor(
      levels(classification$niche_state),
      levels = levels(classification$niche_state)
    )
  )
  sample_layer_summary <- grid %>%
    dplyr::left_join(denominator, by = c("sample", "condition", "layer")) %>%
    dplyr::left_join(
      numerator, by = c("sample", "condition", "layer", "calcium_niche_state")
    ) %>%
    dplyr::mutate(
      number_of_spots = dplyr::coalesce(number_of_spots, 0L),
      percentage_of_spots = 100 * number_of_spots / total_spots
    )
  list(
    idf_weights = scoring$idf_weights,
    module_scores = module_scores,
    module_coverage = scoring$module_coverage,
    spot_results = spot_results,
    thresholds = classification$thresholds,
    sample_layer_summary = sample_layer_summary,
    module_definitions = calcium_module_definitions
  )
}

# ============================================================
# Execute the GSE202011 reference workflow
# ============================================================

if (!exists("obj")) {
  stop("Load the prepared GSE202011 Seurat object as obj before running this script.")
}

calcium_results <- run_calcium_spatial_reference(obj)

idf_weights <- calcium_results$idf_weights
module_scores <- calcium_results$module_scores
module_coverage <- calcium_results$module_coverage
idf_spot_results <- calcium_results$spot_results
idf_thresholds <- calcium_results$thresholds
idf_sample_layer_summary <- calcium_results$sample_layer_summary

metadata_to_add <- idf_spot_results %>%
  dplyr::select(
    spot_id,
    dplyr::all_of(colnames(module_scores)),
    calcium_entry_storage_score,
    calcium_clear_buffer_score,
    calcium_excitability_balance,
    calcium_excitability_ratio,
    calcium_excitability_log2ratio,
    calcium_axis_score,
    calcium_niche_state
  ) %>%
  tibble::column_to_rownames("spot_id")

obj <- Seurat::AddMetaData(obj, metadata = metadata_to_add)

# Principal output objects
#   idf_weights                Dataset-specific spatial gene weights
#   module_scores              Spot-by-module score matrix
#   module_coverage            Represented and missing module genes
#   idf_spot_results            Scores, readouts, metadata and niche states
#   idf_thresholds             Lesional psoriatic reference thresholds
#   idf_sample_layer_summary   Niche burden by section and compartment
#   obj                        Seurat object with scores and niche states
#
# The run_calcium_spatial_reference function also accepts alternative
# quantiles. The study sensitivity analysis uses 0.70 for both axes.
#
# Optional PBMC functions
#   score_calcium_pbmc_module  Count-based scoring across prepared CD45+ RNA cells
#   classify_calcium_pbmc     Lineage thresholds and donor-level state frequencies
