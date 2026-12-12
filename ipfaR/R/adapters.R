# -*- R -*-
# Adapters: run the same IPFA core on base matrices and on the standard
# single-cell containers (Seurat, SingleCellExperiment, SpatialExperiment).

# ---------------------------------------------------------------- internal

.r_to_pandas <- function(x) {
  df <- as.data.frame(x, check.names = FALSE)
  reticulate::r_to_py(df)
}

.cell_ids <- function(x) {
  rn <- rownames(x)
  if (is.null(rn)) paste0("cell_", seq_len(nrow(x))) else as.character(rn)
}

.prep_y <- function(y) {
  if (is.null(y)) return(NULL)
  if (is.factor(y)) return(as.integer(y) - 1L)   # R factor -> 0-based
  as.integer(y)                                  # already 0-based
}

# Expression matrix (cells x genes) -> latent liabilities L (numpy).
.expr_to_liabilities <- function(expr, raw = FALSE) {
  mod <- .get_mod()
  sigmod <- reticulate::import("demos.signatures", convert = FALSE)
  py <- .r_to_pandas(expr)
  if (raw) py <- mod$cp10k_log1p(py)
  scored <- mod$score_signatures(py, sigmod$DEFAULT_SIGNATURES)
  model_input <- scored$rename(columns = list(
    cupro_score = "cuproptosis_score",
    disulf_score = "disulfidptosis_score"))
  model_input <- model_input$assign(LDAM_score = 0.0)
  dmodel <- mod$DeathDecision()
  dmodel$fit(model_input)
  dmodel$liabilities()
}

# Core builder shared by every adapter.
.build_ipfa <- function(expr, y = NULL, groups = NULL, rho = 0.30,
                        alpha = 0.1, order_margin = 0.5, calib_frac = 0.5,
                        seed = 0L, raw = FALSE, do_global = TRUE,
                        do_voi = TRUE, spatial = NULL,
                        source_class = "matrix") {
  mod <- .get_mod()
  L <- .expr_to_liabilities(expr, raw = raw)

  sharp <- mod$structural_sharp_set(L, rho = rho,
                                    order_margin = order_margin)
  y_py <- if (is.null(y)) NULL else reticulate::r_to_py(as.integer(y))
  g_py <- if (is.null(groups)) NULL else
    reticulate::r_to_py(as.character(groups))
  ct <- mod$conformalize_sharp(sharp, y = y_py, groups = g_py, alpha = alpha,
                               calib_frac = calib_frac, seed = as.integer(seed))
  conf_py <- ct[[0]]

  # capture pandas attrs before py_to_r (they do not survive conversion)
  conf_attrs <- reticulate::py_to_r(conf_py$attrs)
  conf_df <- reticulate::py_to_r(conf_py)
  sharp_df <- reticulate::py_to_r(sharp)

  global_list <- list()
  if (do_global) {
    gt <- mod$global_consistent_allocation(sharp)
    global_list <- list(P_global = reticulate::py_to_r(gt[[0]]),
                        diagnostics = reticulate::py_to_r(gt[[1]]))
  }
  voi_list <- list()
  if (do_voi) {
    vt <- mod$minimal_identifying_experiment(L, rho = rho)
    voi_list <- list(table = reticulate::py_to_r(vt[[0]]),
                     recommendation = reticulate::py_to_r(vt[[1]]))
  }

  sp_mat <- if (is.null(spatial)) matrix(numeric(0), 0, 0) else spatial

  methods::new(
    "IpfaResult",
    sharp = sharp_df,
    conformal = c(list(table = conf_df), conf_attrs),
    lo_expanded = reticulate::py_to_r(ct[[1]]),
    hi_expanded = reticulate::py_to_r(ct[[2]]),
    global = global_list,
    voi = voi_list,
    fates = c("cupro", "disulf", "ferro"),
    cell_ids = .cell_ids(expr),
    spatial = sp_mat,
    source_class = source_class)
}

# ----------------------------------------------------------- metadata helpers

.meta_col <- function(meta, col) {
  if (is.null(col)) return(NULL)
  if (!col %in% names(meta)) stop("column '", col, "' not found")
  meta[[col]]
}

.sce_assay <- function(object, assay.type) {
  if (!is.null(assay.type))
    return(SummarizedExperiment::assay(object, assay.type))
  if ("logcounts" %in% SummarizedExperiment::assayNames(object))
    return(SingleCellExperiment::logcounts(object))
  SummarizedExperiment::assay(object, 1)
}

# ----------------------------------------------------- base matrix methods

setMethod("ipfa", "matrix", function(object, ...)
  .build_ipfa(object, source_class = "matrix", ...))

setMethod("ipfa", "data.frame", function(object, ...)
  .build_ipfa(object, source_class = "data.frame", ...))

# ------------------------------------------------ ecosystem method bodies

.ipfa_seurat <- function(object, assay = NULL, layer = c("data", "counts"),
                         label_col = NULL, group_col = NULL, ...) {
  layer <- match.arg(layer)
  m <- SeuratObject::GetAssayData(object, assay = assay, layer = layer)
  if (prod(dim(m)) == 0)
    stop("Seurat layer '", layer, "' is empty; run Seurat::NormalizeData() ",
         "before requesting the 'data' layer")
  expr <- as.data.frame(Matrix::t(m), check.names = FALSE)
  meta <- object[[]]
  .build_ipfa(
    expr,
    y = .prep_y(.meta_col(meta, label_col)),
    groups = .meta_col(meta, group_col),
    raw = layer == "counts",
    source_class = "Seurat", ...)
}

.ipfa_sce <- function(object, assay.type = NULL, label_col = NULL,
                      group_col = NULL, ...) {
  m <- .sce_assay(object, assay.type)
  expr <- as.data.frame(Matrix::t(m), check.names = FALSE)
  cd <- SummarizedExperiment::colData(object)
  .build_ipfa(
    expr,
    y = .prep_y(.meta_col(cd, label_col)),
    groups = .meta_col(cd, group_col),
    raw = FALSE,
    source_class = "SingleCellExperiment", ...)
}

.ipfa_spe <- function(object, assay.type = NULL, label_col = NULL,
                      group_col = NULL, ...) {
  m <- .sce_assay(object, assay.type)
  expr <- as.data.frame(Matrix::t(m), check.names = FALSE)
  cd <- SummarizedExperiment::colData(object)
  sp <- unname(as.matrix(SpatialExperiment::spatialCoords(object)))
  .build_ipfa(
    expr,
    y = .prep_y(.meta_col(cd, label_col)),
    groups = .meta_col(cd, group_col),
    raw = FALSE,
    spatial = sp,
    source_class = "SpatialExperiment", ...)
}

# Called from .onLoad so the soft-dependency classes are only referenced
# when their packages are installed.
.register_ecosystem_methods <- function() {
  if (requireNamespace("SeuratObject", quietly = TRUE))
    setMethod("ipfa", "Seurat", .ipfa_seurat)
  if (requireNamespace("SingleCellExperiment", quietly = TRUE))
    setMethod("ipfa", "SingleCellExperiment", .ipfa_sce)
  if (requireNamespace("SpatialExperiment", quietly = TRUE))
    setMethod("ipfa", "SpatialExperiment", .ipfa_spe)
}
