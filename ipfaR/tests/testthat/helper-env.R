# -*- R -*-
# Configure the Python interpreter and project sys.path before any IPFA call.
# The default sandbox Python ships numpy/pandas/scipy/torch/statsmodels.

.PY <- paste0(
  "C:/Users/19367/AppData/Local/Doubao/User Data/sandbox_runtime/bases/",
  "c98c5042338ed152c6f10ecd8591889f/python/python.exe")

if (file.exists(.PY)) {
  try(reticulate::use_python(.PY, required = TRUE), silent = TRUE)
}

.PROJ <- "D:/LDAM_Metabolism"
options(ipfa.pythonpath = .PROJ)

# guarantee the importable ``demos`` package is discoverable even if the
# ipfaR .onLoad already ran before this helper was sourced
.sys <- reticulate::import("sys", convert = FALSE)
.sys$path$insert(0L, .PROJ)

.SAMPLE_CSV <- paste0(
  .PROJ, "/DeMoS_github/examples/sample_expression.csv")
