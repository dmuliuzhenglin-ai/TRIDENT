# -*- coding: utf-8 -*-
"""Core mechanistic liability / decision model for TRIDENT."""
from __future__ import annotations
import numpy as np
import pandas as pd

DEATH_MODES = ("cupro", "disulf", "ferro")


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30, 30)))


def softmax(L, temperature: float = 1.0):
    L = np.asarray(L, dtype=float) / temperature
    e = np.exp(L - L.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def fit_standardizer(raw: dict) -> dict:
    """Record baseline (mean, std) for every mechanistic axis."""
    return {k: (float(np.mean(v)), float(np.std(v, ddof=0))) for k, v in raw.items()}


def apply_standardizer(raw: dict, scaler: dict) -> dict:
    """Standardise with FIXED baseline parameters (perturbations survive)."""
    out = {}
    for k, v in raw.items():
        mu, sd = scaler[k]
        out[k] = (np.asarray(v, float) - mu) / (sd if sd > 0 else 1.0)
    return out


def _mean_present(df: pd.DataFrame, cols):
    cols = [c for c in cols if c in df.columns]
    return df[cols].mean(axis=1).to_numpy() if cols else None


class DeathDecision:
    """
    Fit a death-mode decision model.

    Parameters
    ----------
    flux_modules : optional dict mapping metabolic axis names to lists of flux
        columns (e.g. {"tca": ["M_7", ...], "lipoyl": ["M_9", "M_10"],
        "gsh": ["M_23", "M_26"], "ppp": ["M_33"]}). When supplied (human
        cohort), metabolic gates are enabled; otherwise the model runs in
        score-only mode (e.g. mouse cohort).
    temperature : softmax temperature on the standardised liabilities.
    """

    def __init__(self, flux_modules: dict | None = None, temperature: float = 1.0):
        self.flux_modules = flux_modules
        self.temperature = temperature
        self.scaler: dict = {}
        self.result_: pd.DataFrame | None = None

    def _build_raw(self, scores: pd.DataFrame, flux: pd.DataFrame | None) -> dict:
        raw = {
            "cupro_g": scores["cuproptosis_score"].to_numpy(float),
            "disulf_g": scores["disulfidptosis_score"].to_numpy(float),
            "FR": scores["FR_score"].to_numpy(float),
            "ldam": scores["LDAM_score"].to_numpy(float),
        }
        if flux is not None and self.flux_modules is not None:
            for axis, cols in self.flux_modules.items():
                vals = _mean_present(flux, cols)
                if vals is not None:
                    raw[axis] = vals
        return raw

    @staticmethod
    def _liabilities(Z: dict, has_flux: bool) -> dict:
        if has_flux:
            Lc = (0.5 * Z["cupro_g"] + 0.5 * Z["lipoyl"]) * (0.5 + 0.5 * sigmoid(Z["tca"]))
            Ld = (0.6 * Z["disulf_g"] - 0.4 * Z["ppp"]) * (0.5 + 0.5 * sigmoid(Z["disulf_g"]))
            Lf = 0.3 * Z["ldam"] - 0.4 * Z["FR"] - 0.3 * Z["gsh"]
        else:
            Lc = Z["cupro_g"] * (0.5 + 0.5 * sigmoid(Z["cupro_g"]))
            Ld = Z["disulf_g"] * (0.5 + 0.5 * sigmoid(Z["disulf_g"]))
            Lf = 0.5 * Z["ldam"] - 0.5 * Z["FR"]

        def z(x):
            x = np.asarray(x, float)
            sd = x.std(ddof=0)
            return (x - x.mean()) / (sd if sd > 0 else 1.0)

        return {"cupro": z(Lc), "disulf": z(Ld), "ferro": z(Lf)}

    def fit(self, scores: pd.DataFrame, flux: pd.DataFrame | None = None) -> "DeathDecision":
        raw = self._build_raw(scores, flux)
        self.scaler = fit_standardizer(raw)
        Z = apply_standardizer(raw, self.scaler)
        has_flux = flux is not None and self.flux_modules is not None and "tca" in Z
        L = self._liabilities(Z, has_flux)
        Lmat = np.column_stack([L[d] for d in DEATH_MODES])
        abs_p = sigmoid(Lmat)
        choice = softmax(Lmat, self.temperature)

        out = scores.reset_index(drop=True).copy()
        for j, d in enumerate(DEATH_MODES):
            out[f"L_{d}"] = L[d]
            out[f"abs_suscept_{d}"] = abs_p[:, j]
            out[f"P_{d}"] = choice[:, j]
        out["dominant_death"] = [DEATH_MODES[i] for i in choice.argmax(1)]
        self.result_ = out
        return out

    def liabilities(self) -> np.ndarray:
        r = self.result_
        return np.column_stack([r[f"L_{d}"] for d in DEATH_MODES])
