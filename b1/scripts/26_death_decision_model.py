# -*- coding: utf-8 -*-
"""
WP5-1  Death-mode decision model (constraint-based, fully computational)
-----------------------------------------------------------------------
For each cell we build three mechanistic *liabilities* (cuproptosis,
disulfidptosis, ferroptosis execution) from death-signature scores and,
when available, scFEA metabolic fluxes. Necessary biochemical conditions
enter as logistic gates. Liabilities are converted to
  (a) absolute susceptibility  sigmoid(L)
  (b) a death-mode choice distribution softmax(L)  (sums to 1 -> "decision").

Standardisation parameters are fit ONCE on the baseline and then held fixed,
so in-silico perturbations (FDX1 knock-down, copper chelation, SLC7A11 /
GPX4 inhibition, GSH supplementation) change the relative levels and produce
real death-mode switching. No wet-lab data are used.

Outputs:
  data/processed/decision_model_human.csv
  data/processed/decision_model_external.csv
  results/decision_model_validation.csv
  results/insilico_intervention_effects.csv
"""
import os, numpy as np, pandas as pd
import config as C

np.random.seed(C.SEED)
PROC = C.DATA_PROC
RES = C.RESULTS
TEMP = 1.0
DEATHS = ["cupro", "disulf", "ferro"]

MOD_TCA_CYCLE = [f"M_{i}" for i in range(7, 14)]
MOD_LIPOYL = ["M_9", "M_10"]
MOD_GSH = ["M_23", "M_26"]
MOD_PPP = ["M_33"]
MOD_FAO = ["M_35"]


def z(x):
    x = np.asarray(x, dtype=float)
    sd = x.std(ddof=0)
    return (x - x.mean()) / (sd if sd > 0 else 1.0)


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def softmax(L, temp=TEMP):
    L = np.asarray(L, dtype=float) / temp
    e = np.exp(L - L.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def _mean_present(df, cols):
    cols = [c for c in cols if c in df.columns]
    return df[cols].mean(axis=1).to_numpy() if cols else None


def make_raw(scores, flux):
    """Raw (unstandardised) mechanistic axes."""
    raw = {
        "cupro_g": scores["cuproptosis_score"].to_numpy(float),
        "disulf_g": scores["disulfidptosis_score"].to_numpy(float),
        "FR": scores["FR_score"].to_numpy(float),
        "ldam": scores["LDAM_score"].to_numpy(float),
    }
    if flux is not None:
        raw["tca"] = _mean_present(flux, MOD_TCA_CYCLE)
        raw["lipoyl"] = _mean_present(flux, MOD_LIPOYL)
        raw["gsh"] = _mean_present(flux, MOD_GSH)
        raw["ppp"] = _mean_present(flux, MOD_PPP)
        raw["fao"] = _mean_present(flux, MOD_FAO)
    return raw


def fit_scaler(raw):
    return {k: (v.mean(), v.std(ddof=0)) for k, v in raw.items()}


def apply_scaler(raw, sc):
    """Standardise with parameters FIXED at baseline (so perturbations survive)."""
    out = {}
    for k, v in raw.items():
        mu, sd = sc[k]
        out[k] = (v - mu) / (sd if sd > 0 else 1.0)
    return out


def liabilities_from_Z(Z, has_flux):
    if has_flux:
        Lc = (0.5 * Z["cupro_g"] + 0.5 * Z["lipoyl"]) * (0.5 + 0.5 * sigmoid(Z["tca"]))
        Ld = (0.6 * Z["disulf_g"] - 0.4 * Z["ppp"]) * (0.5 + 0.5 * sigmoid(Z["disulf_g"]))
        Lf = 0.3 * Z["ldam"] - 0.4 * Z["FR"] - 0.3 * Z["gsh"]
    else:
        Lc = Z["cupro_g"] * (0.5 + 0.5 * sigmoid(Z["cupro_g"]))
        Ld = Z["disulf_g"] * (0.5 + 0.5 * sigmoid(Z["disulf_g"]))
        Lf = 0.5 * Z["ldam"] - 0.5 * Z["FR"]
    return {"cupro": z(Lc), "disulf": z(Ld), "ferro": z(Lf)}


def pipeline(raw, sc, has_flux):
    Z = apply_scaler(raw, sc)
    L = liabilities_from_Z(Z, has_flux)
    Lmat = np.column_stack([L[d] for d in DEATHS])
    return L, sigmoid(Lmat), softmax(Lmat)


# ---------------------------------------------------------------- load
death = pd.read_csv(os.path.join(PROC, "microglia_death_metadata.csv")).rename(
    columns={"ldam_score": "LDAM_score"})
flux = pd.read_csv(os.path.join(PROC, "scfea_output", "microglia_flux.csv")).rename(
    columns={"Unnamed: 0": "barcode"}).set_index("barcode")
flux = flux.loc[death["barcode"].to_numpy()].reset_index(drop=True)

ext = pd.read_csv(os.path.join(PROC, "external_microglia_metadata.csv"))


def attach(scores, flux, tag, out_csv):
    raw = make_raw(scores, flux)
    sc = fit_scaler(raw)
    L, abs_p, choice = pipeline(raw, sc, flux is not None)
    out = scores.copy().reset_index(drop=True)
    for j, d in enumerate(DEATHS):
        out[f"L_{d}"] = L[d]
        out[f"abs_suscept_{d}"] = abs_p[:, j]
        out[f"P_{d}"] = choice[:, j]
    out["dominant_death"] = [DEATHS[i] for i in choice.argmax(1)]
    out["model"] = tag
    out.to_csv(out_csv, index=False)
    return out


hum = attach(death, flux, "human_GSE138852",
             os.path.join(PROC, "decision_model_human.csv"))
mouse = attach(ext, None, "mouse_GSE162610",
               os.path.join(PROC, "decision_model_external.csv"))

# ----------------------------------------------------------- validation
val_rows = []
sig_map = {"cupro": "cuproptosis_score", "disulf": "disulfidptosis_score",
           "ferro": "FR_score"}
for tag, df, sc in [("human", hum, death), ("mouse", mouse, ext)]:
    for d in DEATHS:
        rho = pd.Series(df[f"L_{d}"]).corr(pd.Series(sc[sig_map[d]]), method="spearman")
        val_rows.append({"model": tag, "liability": d,
                         "spearman_vs_signature": rho,
                         "mean_P": df[f"P_{d}"].mean(),
                         "pct_dominant": 100 * (df["dominant_death"] == d).mean()})
    val_rows.append({"model": tag, "liability": "tradeoff rho(FR, P_cupro)",
                     "spearman_vs_signature":
                         pd.Series(df["FR_score"]).corr(df["P_cupro"], method="spearman"),
                     "mean_P": np.nan, "pct_dominant": np.nan})
    val_rows.append({"model": tag, "liability": "tradeoff rho(FR, P_ferro)",
                     "spearman_vs_signature":
                         pd.Series(df["FR_score"]).corr(df["P_ferro"], method="spearman"),
                     "mean_P": np.nan, "pct_dominant": np.nan})
val_df = pd.DataFrame(val_rows)
val_df.to_csv(os.path.join(RES, "decision_model_validation.csv"), index=False)

# ------------------------------------------------------- in-silico interventions
# Counterfactual execution coefficients applied to the STANDARDIZED baseline
# liabilities (baseline = 1). Signs are mechanistically fixed; values are explicit
# assumptions subjected to a dose-response / sensitivity analysis.
Lbase = hum[["L_cupro", "L_disulf", "L_ferro"]].to_numpy()
base_choice = softmax(Lbase)
base_dom = base_choice.argmax(1)

EXEC = {
    "baseline":            {"cupro": 1.0, "disulf": 1.0, "ferro": 1.0},
    "FDX1_knockdown":      {"cupro": 0.40, "disulf": 1.0, "ferro": 1.0},
    "copper_chelation":    {"cupro": 0.25, "disulf": 1.0, "ferro": 1.0},
    "SLC7A11_inhibition":  {"cupro": 1.0, "disulf": 0.40, "ferro": 1.15},
    "GPX4_inhibition":     {"cupro": 1.0, "disulf": 1.0, "ferro": 1.70},
    "GSH_supplementation": {"cupro": 1.0, "disulf": 1.0, "ferro": 0.55},
}
int_rows = []
for name, e in EXEC.items():
    Lp = Lbase * np.array([e["cupro"], e["disulf"], e["ferro"]])
    ch = softmax(Lp)
    dom = ch.argmax(1)
    for j, d in enumerate(DEATHS):
        int_rows.append({"intervention": name, "death": d,
                         "mean_P": ch[:, j].mean(),
                         "delta_P": ch[:, j].mean() - base_choice[:, j].mean()})
    int_rows.append({"intervention": name, "death": "pct_switching_dominant",
                     "mean_P": 100 * (dom != base_dom).mean(), "delta_P": np.nan})
int_df = pd.DataFrame(int_rows)
int_df.to_csv(os.path.join(RES, "insilico_intervention_effects.csv"), index=False)

# dose-response: strength of copper chelation vs cuproptosis choice / switching
dose_rows = []
for ec in [0.10, 0.25, 0.50, 0.75, 1.0]:
    Lp = Lbase * np.array([ec, 1.0, 1.0])
    ch = softmax(Lp)
    dose_rows.append({"cupro_execution_coef": ec,
                      "mean_P_cupro": ch[:, 0].mean(),
                      "pct_switching_dominant": 100 * (ch.argmax(1) != base_dom).mean()})
dose_df = pd.DataFrame(dose_rows)
dose_df.to_csv(os.path.join(RES, "insilico_copper_dose_response.csv"), index=False)

print("=== decision model validation ===")
print(val_df.to_string(index=False))
print("\n=== in-silico interventions (human) ===")
print(int_df.to_string(index=False))
print("\n=== copper chelation dose response ===")
print(dose_df.to_string(index=False))
print("\nSaved decision_model_human/external, validation, intervention + dose response.")
