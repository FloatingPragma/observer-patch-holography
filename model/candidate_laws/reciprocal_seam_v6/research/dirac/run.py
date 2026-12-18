"""Experiment 1: Curved-sphere Spin-1/2 Wilson-Dirac repair spectrum on deposited Levels 1-4."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse.linalg import eigsh

from model.candidate_laws.reciprocal_seam_v6.geometry import (
    build_scalar_laplacian,
    build_wilson_dirac,
    load_sphere,
)

HERE = Path(__file__).resolve().parent


def low_positive_spectrum(H, k=30):
    if H.shape[0] <= 640:
        w = eigvalsh(H.toarray())
        return np.sort(w[w > 1e-7])[:k]
    w = eigsh(H, k=2 * k + 6, sigma=1e-3, which="LM", return_eigenvectors=False)
    return np.sort(w[w > 1e-7])[:k]


def group_multiplets(w, tol=3.5e-2):
    out = []
    for x in w:
        if out and abs(x - out[-1][0]) < tol:
            out[-1][1].append(float(x))
        else:
            out.append([float(x), [float(x)]])
    return [(float(np.mean(g)), len(g), float(np.max(g) - np.min(g))) for _, g in out]


def run(levels=(1, 2, 3, 4), write_receipt: bool = True):
    results = {}
    for L in levels:
        g = load_sphere(L)
        sc = g["spin_check"]
        entry = {
            "cells": g["n"],
            "area_over_4pi": float(g["cell_area"].sum() / (4 * np.pi)),
            "spin_check": sc,
        }
        L_sc = build_scalar_laplacian(g, enrolled_only=False)
        if g["n"] <= 320:
            ws = np.sort(eigvalsh(L_sc.toarray()))[:17]
        else:
            ws = np.sort(eigsh(L_sc, k=17, sigma=-1e-3, which="LM", return_eigenvectors=False))
        entry["scalar_laplacian"] = [(round(m, 5), c, round(sp, 5)) for m, c, sp in group_multiplets(ws, tol=0.15)[:5]]

        for label, kwargs in [
            ("spin12_full_r1", dict(mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)),
            ("spin12_full_r05", dict(mass=0.0, wilson_r=0.5, use_spin_connection=True, enrolled_only=False)),
            ("control_no_spin_conn", dict(mass=0.0, wilson_r=1.0, use_spin_connection=False, enrolled_only=False)),
            (
                "spin12_v5_enrolled",
                dict(
                    mass=0.0,
                    wilson_r=1.0,
                    use_spin_connection=True,
                    enrolled_only=True,
                    restrict_giant_component=True,
                ),
            ),
        ]:
            H = build_wilson_dirac(g, **kwargs)
            pos = low_positive_spectrum(H, k=30)
            mult = group_multiplets(pos, tol=0.04)
            entry[label] = {
                "dim": int(H.shape[0]),
                "lowest_30": [round(float(x), 5) for x in pos],
                "multiplets": [(round(m, 5), c, round(sp, 5)) for m, c, sp in mult[:6]],
            }
        results[str(L)] = entry
    if write_receipt:
        (HERE / "receipt.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    return results


if __name__ == "__main__":
    res = run()
    for L in ("1", "2", "3", "4"):
        m = res[L]["spin12_full_r1"]["multiplets"][:4]
        print(f"Level {L}: {[x[0] for x in m]} mults={[x[1] for x in m]}")
