"""Shared, auditable utilities for reference-projection sensitivity analyses.

The functions deliberately distinguish a relative NNLS projection from a
biological cell/RNA fraction.  In particular, ``fixed_design`` freezes marker
rows and gene scaling before any reference column is added or removed.  That is
the only valid way to attribute a coefficient change to basis composition.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy.optimize import nnls


def fixed_design(
    profiles: pd.DataFrame,
    bulk: pd.DataFrame,
    markers: pd.DataFrame,
    all_types: list[str],
) -> tuple[list[str], pd.DataFrame, pd.DataFrame, pd.Series]:
    """Freeze feature rows and scaling across all later basis comparisons.

    Per tme-deconvolution/signature-collinearity, estimates are sensitivity
    projections when the reference is incomplete or ill-conditioned.
    """
    marker_genes = set(markers.loc[markers.cell_type.isin(all_types), "gene"])
    genes = sorted(marker_genes & set(profiles.index) & set(bulk.index))
    if not genes:
        raise ValueError("no marker genes shared by reference and bulk data")
    pref = profiles.loc[genes, all_types].astype(float)
    b = bulk.loc[genes].astype(float)
    scale = pref.max(axis=1).replace(0, np.nan)
    keep = scale.notna() & np.isfinite(scale)
    return list(np.asarray(genes)[keep]), pref.loc[keep], b.loc[keep], scale.loc[keep]


def fit_projection(
    profiles: pd.DataFrame,
    bulk: pd.DataFrame,
    scale: pd.Series,
    types: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit relative NNLS projection weights and return fit diagnostics."""
    p = profiles.loc[:, types].div(scale, axis=0).fillna(0.0)
    b = bulk.div(scale, axis=0).fillna(0.0)
    out: dict[str, np.ndarray] = {}
    diag: list[dict[str, float | str]] = []
    cond = float(np.linalg.cond(p.values))
    # Algebraically neutral column scaling prevents nearly collinear profiles
    # from generating enormous intermediate coefficients in scipy's solver.
    column_norms = np.linalg.norm(p.values, axis=0)
    column_norms[~np.isfinite(column_norms) | (column_norms == 0)] = 1.0
    design = p.values / column_norms
    for sample in b.columns:
        y = b[sample].values
        # scipy 1.16 can emit overflow warnings from rejected active-set trial
        # states even when the final NNLS solution is finite and optimal.
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=RuntimeWarning,
                                    module=r"scipy\.optimize\._nnls")
            scaled_coef, residual_norm = nnls(design, y)
        coef = scaled_coef / column_norms
        if not np.isfinite(coef).all() or not np.isfinite(residual_norm):
            raise RuntimeError(f"non-finite NNLS solution for sample {sample}")
        total_norm = float(np.linalg.norm(y))
        rel_residual = residual_norm / total_norm if total_norm > 0 else np.nan
        projection = coef / coef.sum() if coef.sum() > 0 else coef
        out[sample] = projection
        diag.append({
            "sample": sample,
            "condition_number": cond,
            "relative_residual_norm": rel_residual,
            "n_features": len(p),
            "n_profiles": len(types),
        })
    weights = pd.DataFrame(out, index=types).T
    diagnostics = pd.DataFrame(diag).set_index("sample")
    return weights, diagnostics
