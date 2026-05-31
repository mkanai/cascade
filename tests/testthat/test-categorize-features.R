# test-categorize-features.R
#
# Direct tests for the exported categorize_features() wrapper. The underlying
# C++ kernel (categorize_features_from_acat) and the Cochran's-Q heterogeneity
# engine are covered elsewhere; here we pin down the wrapper's own contract:
#   * lfsr lookup selection by feature_type (eqtl vs caqtl),
#   * column renaming (primary_category -> cell_type_specificity,
#     feature_id -> {gene,peak}_id),
#   * the list(categories, variant_details) return shape.
#
# Test features are kept at <=1 significant cell type so the heavy
# cross-cell-type variant pattern path is not exercised here (it has dedicated
# tests); a single meta_data row is supplied so the heterogeneity step runs.

library(data.table)

# Full L1 column names matching DEFAULT_CELL_HIERARCHY.
CT <- function(name) paste0("predicted.celltype.l1.", name)
DEFAULT_CTS <- c("Mono", "DC", "NK", "B", "CD4_T", "CD8_T", "other_T")

# Build a wide acat_matrix: feature_id + one column per L1 cell type.
build_acat <- function(feature_ids, sig_map = list(), default_q = 0.5) {
  df <- data.frame(feature_id = feature_ids, stringsAsFactors = FALSE)
  for (ct in DEFAULT_CTS) {
    col <- CT(ct)
    df[[col]] <- vapply(feature_ids, function(fid) {
      v <- sig_map[[fid]]
      if (!is.null(v) && ct %in% names(v)) v[[ct]] else default_q
    }, numeric(1))
  }
  df
}

# Minimal meta_data with the columns the Cochran's-Q path requires. One row is
# enough to create the pattern/n_variants columns; the referenced feature is
# single-cell-type so no hierarchical variant analysis is triggered.
build_meta <- function(feature_id, variant_id = "chr1:100:A:G") {
  data.table::data.table(
    feature_id = feature_id,
    variant_id = variant_id,
    direction = "+",
    cochran_q_pval = 0.5,
    max_pip = 0.9,
    max_chisq = 2.0
  )
}

# variant_feature_specificity only needs its key columns here (the path that
# reads the remaining columns is not reached for <2-sig-ct features).
empty_vfs <- function() {
  data.table::data.table(
    variant_id = character(),
    feature_id = character(),
    feature_type = character(),
    variant_specificity = character(),
    significant_cell_types = character()
  )
}

test_that("categorize_features (gene) returns the documented list shape", {
  acat <- build_acat(
    c("G1", "G2", "G3"),
    sig_map = list(
      G1 = c(Mono = 0.01), # significant in one L1 cell type
      G2 = c(CD4_T = 0.02) # significant in one L1 cell type
      # G3: nothing significant
    )
  )
  feature_data <- list(acat_matrix = acat)
  lfsr_results <- list(eqtl_feature = NULL)

  res <- suppressMessages(categorize_features(
    feature_data = feature_data,
    lfsr_results = lfsr_results,
    susie_results = NULL,
    meta_data = build_meta("G1"),
    variant_feature_specificity = empty_vfs(),
    feature_type = "gene",
    use_cs_clusters = FALSE
  ))

  expect_type(res, "list")
  expect_named(res, c("categories", "variant_details"), ignore.order = TRUE)
  cats <- res$categories
  expect_true(nrow(cats) == 3L)
})

test_that("categorize_features (gene) renames id and category columns", {
  acat <- build_acat(c("G1", "G2"), sig_map = list(G1 = c(Mono = 0.01)))
  res <- suppressMessages(categorize_features(
    feature_data = list(acat_matrix = acat),
    lfsr_results = list(eqtl_feature = NULL),
    susie_results = NULL,
    meta_data = build_meta("G1"),
    variant_feature_specificity = empty_vfs(),
    feature_type = "gene",
    use_cs_clusters = FALSE
  ))
  cats <- res$categories
  expect_true("gene_id" %in% names(cats))
  expect_false("feature_id" %in% names(cats))
  expect_true("cell_type_specificity" %in% names(cats))
  expect_false("primary_category" %in% names(cats))
})

test_that("categorize_features assigns only valid hierarchy categories", {
  acat <- build_acat(
    c("G1", "G2", "G3"),
    sig_map = list(G1 = c(Mono = 0.01), G2 = c(CD4_T = 0.02))
  )
  res <- suppressMessages(categorize_features(
    feature_data = list(acat_matrix = acat),
    lfsr_results = list(eqtl_feature = NULL),
    susie_results = NULL,
    meta_data = build_meta("G1"),
    variant_feature_specificity = empty_vfs(),
    feature_type = "gene",
    use_cs_clusters = FALSE
  ))
  cats <- res$categories
  valid <- cascade::DEFAULT_CELL_HIERARCHY$category_labels
  expect_true(all(cats$cell_type_specificity %in% valid))

  # G3 (nothing significant) must land in "No significance".
  g3 <- cats$cell_type_specificity[cats$gene_id == "G3"]
  expect_equal(g3, "No significance")
})

test_that("categorize_features adds variant heterogeneity columns", {
  acat <- build_acat(c("G1"), sig_map = list(G1 = c(Mono = 0.01)))
  res <- suppressMessages(categorize_features(
    feature_data = list(acat_matrix = acat),
    lfsr_results = list(eqtl_feature = NULL),
    susie_results = NULL,
    meta_data = build_meta("G1"),
    variant_feature_specificity = empty_vfs(),
    feature_type = "gene",
    use_cs_clusters = FALSE
  ))
  expect_true(all(c("variant_heterogeneity", "n_variants") %in% names(res$categories)))
})

test_that("categorize_features (peak) uses caqtl lfsr and peak_id column", {
  acat <- build_acat(c("P1", "P2"), sig_map = list(P1 = c(Mono = 0.01)))
  res <- suppressMessages(categorize_features(
    feature_data = list(acat_matrix = acat),
    lfsr_results = list(caqtl_feature = NULL),
    susie_results = NULL,
    meta_data = build_meta("P1"),
    variant_feature_specificity = empty_vfs(),
    feature_type = "peak",
    use_cs_clusters = FALSE
  ))
  expect_true("peak_id" %in% names(res$categories))
  expect_false("gene_id" %in% names(res$categories))
  expect_equal(nrow(res$categories), 2L)
})
