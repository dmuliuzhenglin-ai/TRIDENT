# =============================================================================
# run_all.ps1 - one-click, end-to-end reproduction of the full project:
# WP1 (flux inference + metabolomics) -> WP2 (death trade-off) ->
# external validation -> WP3 (spatial) -> WP4 (evidence integration) ->
# WP5 (decision model, causal DAG, trajectory, generalizability, XGBoost/SHAP,
# proteomics; packaged as the reusable TRIDENT tool).
# Python does flux inference & statistics; R renders vector figures.
# Exploratory scripts (11-14, 19, _explore_*) are intentionally excluded.
# Stops at the first failing step.
# =============================================================================

$ErrorActionPreference = "Stop"

# Portable repo root: this script lives in <ROOT>\scripts.
$SCRIPTS   = Split-Path -Parent $MyInvocation.MyCommand.Path
$ROOT      = Split-Path -Parent $SCRIPTS
$SCFEA     = Join-Path $ROOT "data\reference\tools\scFEA-master"
$OUT_FLUX  = Join-Path $ROOT "data\processed\scfea_output\microglia_flux.csv"
$OUT_BAL   = Join-Path $ROOT "data\processed\scfea_output\microglia_balance.csv"

Set-Location $ROOT
# Expose the portable root to config.py and the R scripts.
$env:LDAM_ROOT = $ROOT
$env:PYTHONPATH = Join-Path $SCRIPTS "_stubs"

function Run-Python($file) {
    Write-Host "`n===== python $file =====" -ForegroundColor Cyan
    python (Join-Path $SCRIPTS $file)
    if ($LASTEXITCODE -ne 0) { throw "Step failed: $file" }
}

function Run-R($file) {
    Write-Host "`n===== R $file =====" -ForegroundColor Cyan
    # Prefer Rscript on PATH; fall back to standard install locations.
    $rscript = Get-Command Rscript.exe -ErrorAction SilentlyContinue
    if ($rscript) {
        & $rscript.Source (Join-Path $SCRIPTS $file)
    } else {
        $candidates = @(
            "C:\Program Files\R\R-4.4.3\bin\Rscript.exe",
            "D:\R\R-4.4.3\bin\Rscript.exe"
        )
        $found = $candidates | Where-Object { Test-Path $_ } | Select-Object -First 1
        if (-not $found) { throw "Rscript.exe not found on PATH or in standard locations." }
        & $found (Join-Path $SCRIPTS $file)
    }
    if ($LASTEXITCODE -ne 0) { throw "R step failed: $file" }
}

# 1. measured metabolomics parsing
Run-Python "00_load_metabolomics.py"

# 2. scFEA input preparation
Run-Python "01_prepare_scfea_input.py"

# 3. scFEA flux inference (full output paths so files land in scfea_output)
Write-Host "`n===== scFEA flux inference =====" -ForegroundColor Cyan
python (Join-Path $SCFEA "src\scFEA.py") `
    --data_dir       (Join-Path $SCFEA "data") `
    --input_dir      (Join-Path $ROOT "data\processed") `
    --test_file      "scfea_input_microglia.csv" `
    --moduleGene_file "module_gene_m168.csv" `
    --stoichiometry_matrix "cmMat_c70_m168.csv" `
    --cName_file     "cName_c70_m168.csv" `
    --sc_imputation  False `
    --res_dir        (Join-Path $ROOT "data\processed\scfea_output") `
    --output_flux_file  $OUT_FLUX `
    --output_balance_file $OUT_BAL
if ($LASTEXITCODE -ne 0) { throw "scFEA failed" }

# 4-6. WP1 three-layer validation
Run-Python "03_flux_contrast.py"
Run-Python "04_lipid_class_direction.py"
Run-Python "05_concordance.py"

# WP2: death-mode scores, flux coupling, trade-off
Run-Python "07_death_scores.py"
Run-Python "08_flux_coupling.py"
Run-Python "09_tradeoff.py"

# External validation on independent mouse cohort (GSE162610): load + score,
# trade-off reproduction, cross-dataset consistency.
Run-Python "15_external_load_scores.py"
Run-Python "16_external_tradeoff.py"
Run-Python "17_cross_dataset_summary.py"

# R vector figures (WP1 Figure 1-2, WP2 Figure 3, external Figure 4)
Run-R "06_make_figures.R"
Run-R "10_make_wp2_figures.R"
Run-R "18_make_external_figures.R"

# WP3 spatial: load + score two Visium platforms, trade-off/Moran's I,
# mixed-spot sign diagnostic.
Run-Python "20_spatial_load_scores.py"
Run-Python "21_spatial_tradeoff.py"
Run-Python "22_diagnose_spatial_sign.py"
Run-R "23_make_wp3_figures.R"

# WP4 integration: auditable master evidence table + master integration figure.
Run-Python "24_master_evidence.py"
Run-R "25_make_master_figure.R"

# WP5 innovation: decision model, causal DAG, pseudotime, generalizability,
# XGBoost/SHAP, proteomics integration, then the WP5 composite figure.
Run-Python "26_death_decision_model.py"
Run-Python "27_causal_dag.py"
Run-Python "28_pseudotime_trajectory.py"
Run-Python "29_generalizability.py"
Run-Python "30_xgb_shap.py"
Run-Python "31_proteomics.py"
Run-R "32_make_wp5_figure.R"

# WP6 algorithmic contributions: constrained allocation, ICP + structural
# counterfactual, conformal uncertainty, differentiable surrogate + figure.
Run-Python "33_wp6_algorithms.py"
Run-R "34_make_wp6_figure.R"

# WP7 robustness & translation: mixed models, sample-level inference, lag and
# IV, permutation/sensitivity, DGIdb drug mapping, GRN + cell communication.
Run-Python "35_wp7_statistical_robustness.py"
Run-Python "36_wp7_drug_targets.py"
Run-Python "37_wp7_grn_communication.py"
Run-R "38_make_wp7_figure.R"

# WP8 advanced validation: negative controls + method benchmark, independent
# FDX1-perturbation validation, MR/coloc engine (42 skips if data absent).
Run-Python "39_wp8_benchmark.py"
Run-Python "40_wp8_perturbation.py"
Run-Python "41_wp8_mr.py"
Run-Python "42_wp8_persister.py"
Run-R "43_make_wp8_figure.R"

# WP9 methods-grade upgrades: learnable plug-in model, simulation benchmark,
# end-to-end uncertainty, identifiability analysis, then the WP9 figure.
Run-Python "44_wp9_methods.py"
Run-R "45_make_wp9_figure.R"

# WP10 original estimators: random-set partial-ID, structural trade-off theta,
# stoichiometrically-constrained OT, then the WP10 figure.
Run-Python "46_wp10_original_algorithms.py"
Run-R "47_make_wp10_figure.R"

Write-Host "`nAll steps (WP1 -> WP2 -> external -> WP3 -> WP4 -> WP5 -> WP6 -> WP7 -> WP8 -> WP9 -> WP10) completed successfully." -ForegroundColor Green
Write-Host "Figures: $ROOT\figures ; Results: $ROOT\results ; Docs: $ROOT\docs ; Package: $ROOT\demos"
