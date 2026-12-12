# ipfaR

R interface to **IPFA (Identifiability-aware Partial Fate Allocation)**. The
scientific core is the Python package `demos`; this package calls it through
[reticulate](https://rstudio.github.io/reticulate/), so you get native R
objects (matrices convert to numpy, pandas DataFrames convert to R
`data.frame`s) without rewriting the algorithms.

Version 0.2.0 adds a native R workflow: an **`IpfaResult` S4 class**, direct
methods for the standard single-cell containers, and **ggplot2** plots.

## Installation

1. Install the Python core once:

```r
install.packages("reticulate")      # if not already installed
reticulate::py_install("demos-death", pip = TRUE)
```

If `demos` is a local project rather than a PyPI package, point R at its
parent directory before loading:

```r
options(ipfa.pythonpath = "D:/LDAM_Metabolism")
```

2. Install this package from the local folder:

```r
# from a shell (with R on PATH): R CMD INSTALL ipfaR
# or from R:
install.packages("path/to/ipfaR", repos = NULL, type = "source")
```

## Quick start — single-cell containers

The same `ipfa()` call works on a base matrix, a **Seurat** object, a
**SingleCellExperiment** or a **SpatialExperiment**:

```r
library(ipfaR)

# Seurat (assay/layer are optional; metadata columns supply labels/groups)
res <- ipfa(seurat_obj, layer = "data",
            label_col = "condition", group_col = "sample",
            rho = 0.30, alpha = 0.10)

# SingleCellExperiment / SpatialExperiment
res <- ipfa(sce_object, label_col = "condition")
res <- ipfa(spatial_object)          # spatial coordinates are captured
res
```

`res` is an `IpfaResult`. Accessors:

```r
ipfaSharp(res)        # anchor probabilities + sharp lo/hi intervals
ipfaConformal(res)    # calibration table, Q, target/empirical coverage
ipfaGlobal(res)       # mass-consistent reconciliation + diagnostics
ipfaVoi(res)          # experiment ranking + recommendation
ipfaFates(res)        # fate labels
ipfaCellIds(res)      # cell/spot identifiers
ipfaSpatial(res)      # spatial coordinates
```

## Plots (ggplot2, save as vector PDF)

```r
library(ggplot2)
autoplot(res, type = "width")      # sharp interval width per cell
autoplot(res, type = "interval")   # anchor with lo/hi for one fate
autoplot(res, type = "coverage")   # target vs empirical coverage
autoplot(res, type = "voi")        # value-of-information ranking
autoplot(res, type = "spatial")    # width mapped on spot coordinates

ggsave("ipfa_width.pdf", autoplot(res, type = "width"), width = 7, height = 6)
```

## Low-level API

The original wrappers remain available: `ipfa_fit`, `structural_sharp_set`,
`conformalize_sharp`, `global_consistent_allocation`,
`minimal_identifying_experiment` and `install_ipfa`.

## License

MIT. See `LICENSE`.
