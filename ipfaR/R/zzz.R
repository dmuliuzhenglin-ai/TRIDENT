# Package-level environment holding the (lazily loaded) Python module
.ipfa_env <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  # Optionally add project / local paths to sys.path before importing 'demos'.
  # Set with: options(ipfa.pythonpath = "D:/LDAM_Metabolism")
  py_path <- getOption("ipfa.pythonpath")
  if (!is.null(py_path)) {
    # convert=FALSE keeps sys.path as a Python list so insert() is callable
    sys <- reticulate::import("sys", convert = FALSE)
    for (p in as.character(py_path)) {
      sys$path$insert(0L, p)
    }
  }
  .ipfa_env$mod <- tryCatch(
    reticulate::import("demos", delay_load = TRUE, convert = FALSE),
    error = function(e) NULL
  )
  # Register Seurat/SCE/SpatialExperiment methods only when those packages exist.
  .register_ecosystem_methods()
}

# Internal: return the cached Python module or import it on first real use.
.get_mod <- function() {
  if (is.null(.ipfa_env$mod)) {
    .ipfa_env$mod <- reticulate::import("demos", delay_load = TRUE, convert = FALSE)
  }
  .ipfa_env$mod
}
