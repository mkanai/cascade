# test-create-cell-hierarchy.R
#
# Direct unit tests for the exported create_cell_hierarchy() constructor and its
# print method. Covers the returned structure, automatic category-label
# generation across grouping configurations, full column-name construction, and
# every validation guard.

test_that("create_cell_hierarchy builds a well-formed CellTypeHierarchy", {
  h <- create_cell_hierarchy(
    lineages = list(myeloid = c("Mono", "DC"), lymphoid = c("NK", "B"))
  )

  expect_s3_class(h, "CellTypeHierarchy")
  expect_setequal(
    names(h),
    c(
      "lineages", "subgroups", "bulk", "other", "mapping_to_l1",
      "column_prefix", "category_labels", "l1_columns", "bulk_columns",
      "other_columns", "l1_cell_types", "n_grouping_levels"
    )
  )
  expect_setequal(h$l1_cell_types, c("Mono", "DC", "NK", "B"))
})

test_that("category labels: no subgroups -> 4 fixed + 1 lineage level (5 total)", {
  h <- create_cell_hierarchy(
    lineages = list(A = c("a1", "a2"), B = c("b1", "b2"))
  )
  expect_equal(h$n_grouping_levels, 1L)
  expect_equal(
    h$category_labels,
    c(
      "Cross-lineage shared", "Likely shared but underpowered",
      "Lineage-specific", "Single cell-type", "No significance"
    )
  )
})

test_that("category labels: single-group subgroup level uses the group name", {
  h <- create_cell_hierarchy(
    lineages = list(myeloid = c("Mono", "DC"), lymphoid = c("CD4_T", "CD8_T")),
    subgroups = list(list("T-cell" = c("CD4_T", "CD8_T")))
  )
  expect_equal(h$n_grouping_levels, 2L)
  expect_equal(
    h$category_labels,
    c(
      "Cross-lineage shared", "Likely shared but underpowered",
      "Lineage-specific", "T-cell-specific", "Single cell-type",
      "No significance"
    )
  )
})

test_that("category labels: multi-group subgroup level falls back to 'Subgroup'", {
  h <- create_cell_hierarchy(
    lineages = list(
      myeloid  = c("Mono", "DC"),
      lymphoid = c("CD4_T", "CD8_T", "NK", "B")
    ),
    subgroups = list(
      list("T-cell" = c("CD4_T", "CD8_T"), "innate-lymph" = c("NK"))
    )
  )
  expect_true("Subgroup-specific" %in% h$category_labels)
})

test_that("category labels: explicit level label attribute is honored", {
  level <- list("T-cell" = c("CD4_T", "CD8_T"), "B-ish" = c("B"))
  attr(level, "label") <- "Lymphoid-subset"
  h <- create_cell_hierarchy(
    lineages = list(
      myeloid  = c("Mono", "DC"),
      lymphoid = c("CD4_T", "CD8_T", "B")
    ),
    subgroups = list(level)
  )
  expect_true("Lymphoid-subset-specific" %in% h$category_labels)
})

test_that("column names are built from the prefix (default and custom)", {
  h <- create_cell_hierarchy(
    lineages = list(myeloid = "Mono", lymphoid = "B"),
    bulk = "PBMC", other = "other"
  )
  expect_equal(unname(h$l1_columns[["Mono"]]), "predicted.celltype.l1.Mono")
  expect_equal(unname(h$bulk_columns[["PBMC"]]), "predicted.celltype.l1.PBMC")
  expect_equal(unname(h$other_columns[["other"]]), "predicted.celltype.l1.other")

  h2 <- create_cell_hierarchy(
    lineages = list(myeloid = "Mono", lymphoid = "B"),
    column_prefix = "ct"
  )
  expect_equal(unname(h2$l1_columns[["Mono"]]), "ct.l1.Mono")
})

test_that("bulk/other columns are empty (not NULL) when unset", {
  h <- create_cell_hierarchy(lineages = list(A = "a1", B = "b1"))
  expect_identical(h$bulk_columns, character(0))
  expect_identical(h$other_columns, character(0))
})

test_that("mapping_to_l1 may target lineage L1 types or 'other' types", {
  expect_silent(
    create_cell_hierarchy(
      lineages = list(myeloid = "Mono", lymphoid = "B"),
      other = "other",
      mapping_to_l1 = list(CD14_Mono = "Mono", HSPC = "other")
    )
  )
})

test_that("the shipped DEFAULT_CELL_HIERARCHY has the documented 6 categories", {
  expect_s3_class(DEFAULT_CELL_HIERARCHY, "CellTypeHierarchy")
  expect_length(DEFAULT_CELL_HIERARCHY$category_labels, 6)
  expect_equal(DEFAULT_CELL_HIERARCHY$n_grouping_levels, 2L)
})

test_that("print.CellTypeHierarchy returns its input invisibly and reports lineages", {
  h <- create_cell_hierarchy(lineages = list(myeloid = "Mono", lymphoid = "B"))
  expect_output(print(h), "CellTypeHierarchy")
  expect_output(print(h), "Lineages")
  expect_invisible(print(h))
})

# --- Validation guards ---

test_that("fewer than two lineages is rejected", {
  expect_error(
    create_cell_hierarchy(lineages = list(only_one = c("a", "b"))),
    "2\\+ entries"
  )
})

test_that("unnamed lineages are rejected", {
  expect_error(
    create_cell_hierarchy(lineages = list(c("a"), c("b"))),
    "named list"
  )
})

test_that("L1 cell types overlapping across lineages are rejected", {
  expect_error(
    create_cell_hierarchy(lineages = list(A = c("x", "y"), B = c("y", "z"))),
    "must not overlap"
  )
})

test_that("subgroup with cell types absent from all lineages is rejected", {
  expect_error(
    create_cell_hierarchy(
      lineages = list(A = c("a1", "a2"), B = c("b1", "b2")),
      subgroups = list(list("bad" = c("a1", "ghost")))
    ),
    "not in any lineage"
  )
})

test_that("subgroup spanning multiple lineages is rejected", {
  expect_error(
    create_cell_hierarchy(
      lineages = list(A = c("a1", "a2"), B = c("b1", "b2")),
      subgroups = list(list("cross" = c("a1", "b1")))
    ),
    "spans multiple lineages"
  )
})

test_that("invalid mapping target is rejected", {
  expect_error(
    create_cell_hierarchy(
      lineages = list(A = "a1", B = "b1"),
      mapping_to_l1 = list(sub = "nonexistent")
    ),
    "not an L1 cell type"
  )
})

test_that("bulk/other overlapping lineage L1 types are rejected", {
  expect_error(
    create_cell_hierarchy(
      lineages = list(A = "a1", B = "b1"), bulk = "a1"
    ),
    "bulk types must not overlap"
  )
  expect_error(
    create_cell_hierarchy(
      lineages = list(A = "a1", B = "b1"), other = "b1"
    ),
    "other types must not overlap"
  )
})
