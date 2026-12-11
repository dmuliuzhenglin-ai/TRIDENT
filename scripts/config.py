# -*- coding: utf-8 -*-
"""
LDAM Metabolism Project - central configuration
All paths, seeds, group definitions and analysis parameters live here.
Import in every script:  from config import *

Portability
-----------
The project root is NOT hard-coded. It is resolved in this order:
  1. environment variable LDAM_ROOT, if set;
  2. otherwise the repository root inferred from this file's location
     (this file lives at <ROOT>/scripts/config.py, so the root is two
     levels up).
Large third-party datasets (GEO matrices) are not stored in version
control. Place them under the standard data/raw/<accession> folders
listed in DATA_SOURCES; download URLs and target folders are documented
in README.md ("Data acquisition"). If a required dataset is missing,
scripts exit non-fatally with an explicit message instead of crashing.
"""
from __future__ import annotations
import os
import sys

# ----------------------------------------------------------------------------
# Paths (portable root)
# ----------------------------------------------------------------------------
ROOT = os.path.abspath(
    os.environ.get("LDAM_ROOT")
    or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
DATA = os.path.join(ROOT, "data")
DATA_RAW = os.path.join(DATA, "raw")
DATA_PROC = os.path.join(DATA, "processed")
DATA_METAB = os.path.join(DATA, "metabolomics")
DATA_REF = os.path.join(DATA, "reference")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
DOCS = os.path.join(ROOT, "docs")

for _d in (DATA_RAW, DATA_PROC, DATA_METAB, DATA_REF, RESULTS, FIGURES, DOCS):
    os.makedirs(_d, exist_ok=True)

# ----------------------------------------------------------------------------
# External dataset standard locations (large files; not in version control)
# ----------------------------------------------------------------------------
GSE138852_DIR = os.path.join(DATA_RAW, "GSE138852")
GSE162610_DIR = os.path.join(DATA_RAW, "GSE162610")
GSE301260_DIR = os.path.join(DATA_RAW, "GSE301260")

# Download registry: logical name -> (standard path, public URL)
DATA_SOURCES = {
    "GSE138852": (
        GSE138852_DIR,
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138852",
    ),
    "GSE162610": (
        GSE162610_DIR,
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162610",
    ),
    "GSE301260": (
        GSE301260_DIR,
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301260",
    ),
}


def require(path, label):
    """Return True if *path* exists; otherwise print a clear, non-fatal
    skip message and exit 0 so an end-to-end driver is not interrupted
    by an optional, not-yet-downloaded dataset."""
    if os.path.exists(path):
        return True
    print("[skip] %s not found:" % label)
    print("       " + path)
    print("       Download URL and target folder: see README.md -> 'Data acquisition'.")
    sys.exit(0)


# ----------------------------------------------------------------------------
# Reproducibility
# ----------------------------------------------------------------------------
SEED = 20261209
N_PERM = 10000          # sample-level permutations for small-n contrasts
N_BOOT = 2000           # bootstrap resamples
FDR_ALPHA = 0.05
DIRECTION_ALPHA = 0.05  # for binomial / permutation direction tests

# ----------------------------------------------------------------------------
# MTBLS8856 (human brain, 6 TLE vs 6 non-epileptic controls, 3 pooled QC)
# ----------------------------------------------------------------------------
MTBLS8856_DIR = os.path.join(DATA_METAB, "MTBLS8856")
MTBLS8856_FILES = {
    "NEG": "m_MTBLS8856_LC-MS_negative_reverse-phase_metabolite_profiling_v2_maf.tsv",
    "POS": "m_MTBLS8856_LC-MS_positive_reverse-phase_metabolite_profiling_v2_maf.tsv",
}
MTBLS8856_GROUPS = {
    "control": ["CTL_1", "CTL_2", "CTL_3", "CTL_4", "CTL_5", "CTL_6"],
    "TLE":     ["TLE_1", "TLE_2", "TLE_3", "TLE_4", "TLE_5", "TLE_6"],
    "QC":      ["QC01", "QC02", "QC03"],
}
# MAF annotation columns (standard MetaboLights MAF)
MAF_ANNOT_COLS = [
    "database_identifier", "chemical_formula", "smiles", "inchi",
    "metabolite_identification", "mass_to_charge", "retention_time",
    "charge", "reliability", "search_engine", "search_engine_score",
]
# Feature filtering
MIN_NONZERO = 0.5        # keep feature detected in >= this fraction of case+ctrl samples
MIN_SAMPLES = 6          # absolute minimum number of detected samples
ZERO_EPS_FACTOR = 0.5    # half-min imputation factor for zeros before log2

# ----------------------------------------------------------------------------
# scFEA tool (upstream: https://github.com/changwn/scFEA)
# ----------------------------------------------------------------------------
SCFEA_DIR = os.path.join(DATA_REF, "tools", "scFEA-master")
SCFEA_SRC = os.path.join(SCFEA_DIR, "src", "scFEA.py")
SCFEA_DATA = os.path.join(SCFEA_DIR, "data")
SCFEA_HUMAN = {
    "module_gene": "module_gene_m168.csv",
    "stoich": "cmMat_c70_m168.csv",
    "cname": "cName_c70_m168.csv",
}
SCFEA_MOUSE = {
    "module_gene": "module_gene_complete_mouse_m168.csv",
    "stoich": "cmMat_complete_mouse_c70_m168.csv",
    "cname": "cName_complete_mouse_c70_m168.csv",
}

# ----------------------------------------------------------------------------
# GSE138852 (human AD brain scRNA, microglia subset used for scFEA demo)
# Standard in-project locations; files are downloaded, not committed.
# ----------------------------------------------------------------------------
GSE138852_COUNTS = os.path.join(GSE138852_DIR, "GSE138852_counts.csv.gz")
GSE138852_COV = os.path.join(GSE138852_DIR, "GSE138852_covariates.csv.gz")
LDAM_GENESET = os.path.join(DATA_REF, "genesets", "LDAM_geneset.txt")

# ----------------------------------------------------------------------------
# Contrast metadata
# ----------------------------------------------------------------------------
CONTRAST_NAME = "TLE_vs_control"
