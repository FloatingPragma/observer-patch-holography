"""Stock prices invisible to free motion, and a separate two-holder comparison."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from ...dynamics import RATE, WORK_PER_PHASE, Sector
from ...source import check_chart

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parents[2] / "reciprocal_seam/openwave/row_14"
G = WORK_PER_PHASE * RATE
# Double counts as upper + lower. Entries correspond to the seven parent labels.
Y = (0, 2, 2, 2, -3, -3, -6)
M = (0, 1, 1, 1, 1, 1, 2)
TOL = 0.0002


def inputs(mounted):
    header = check_chart(mounted)
    prices = [PREVIOUS / k / "result.json" for k in ("upper_cost", "recoil_account")]
    proofs = [sha256(p.read_bytes()).hexdigest() for p in prices]
    a, b = [json.loads(p.read_bytes()) for p in prices]
    if a["prior_sha256"] != proofs[1] or any(
        header[key] != old[key]
        for old in (a, b)
        for key in ("seed", "release", "manifest_sha256", "archive_sha256")
    ):
        raise ValueError("Different source or predecessor")
    if a["bridge"] != [12, 16] or header["contacts"][0]["edge"] != [16, 12]:
        raise ValueError("Expected the same bridge")
    gaps = [F(r["neutral"]) - F(r["positive"]) for r in b["layouts"][1]["records"]]
    eps = F(str(a["requirement"]["epsilon"]))
    margin = min(gaps) - F(1, 6) - eps
    if abs(float(margin) - a["requirement"]["threshold"]) > 1e-9:
        raise ValueError("Check previous upper-price requirement")
    return header, proofs, gaps, float(margin)


def original(gaps):
    """A scalar shift on each sector can still change a regional assignment."""
    price = [F(q, 9) - F(y, 18) for q, y in zip(CHARGE_THIRDS, Y, strict=True)]
    for i in range(7):
        for j in range(7):
            for t in (*repair_terms(i, j), swap_term(i, j)):
                for p in (M, CHARGE_THIRDS, Y, price):
                    if p[i] + p[j] != p[t.left] + p[t.right]:
                        raise ValueError("Inventory changes")
    # An upper at 16 moves to 12. A sharp location is readable even though
    # both transfers would give exactly zero electric current.
    s = Sector(((16, 12),), {16: 4, 12: 0}, (0,))
    p = [s.distribution(n)[(4, 0)] for n in range(3)]
    return dict(
        primary_inputs=49,
        upper_at_12=p,
        prices=list(map(str, price)),
        field_only=list(map(str, gaps)),
        with_prices=[str(g + price[5] - price[4]) for g in gaps],
    )


def comparator(neutral=0.0, charged=0.0, *, enabled=True):
    """Different grammar. Rows vacuum, U anti-U (both orders), L anti-L (both)."""
    eye = np.eye(5)
    swap = eye[[0, 2, 1, 4, 3]]
    r = np.array([1, -0.5, -0.5, -0.5, -0.5])
    convert = eye - np.outer(r, r) if enabled else eye
    diagonal = [0, neutral, neutral, 0.5 + charged, 0.5 + charged]
    h = np.diag(diagonal) + G * (2 * eye - swap - convert)
    # Two independent sharp launches at count two. No conditional selection.
    arms = expm(-2j * h / WORK_PER_PHASE)[:, :2]
    p = abs(arms.T) ** 2
    signs = (arms.conj().T @ convert @ arms).diagonal().real
    return dict(
        neutral=p[:, 1:3].sum(axis=1).tolist(),
        charged=p[:, 3:].sum(axis=1).tolist(),
        initial_sign=convert.diagonal()[:2].tolist(),
        final_sign=signs.tolist(),
    )


def decode(report, eps=0.0):
    d = np.column_stack((report["neutral"], report["charged"]))
    d[1, 0] -= 1
    w = G * (np.asarray(report["final_sign"]) - report["initial_sign"])
    det = float(np.linalg.det(d))
    floor = abs(det) - eps * float(np.sum(abs(d))) - 2 * eps**2
    if floor <= 0:
        return None
    x, cost = np.linalg.solve(d, w)
    # Errors in both X readings and the two final pair fractions. The sharp
    # initial pair fractions are exact. Bound the residual at the nominal fit.
    residual = eps * (2 * G + abs(x) + abs(cost))
    error = residual * (sum(abs(d[:, 1])) + 2 * eps) / floor
    return dict(
        determinant=det,
        neutral_sum=float(x),
        charged_sum=float(cost - 0.5),
        neutral_error=float(error),
    )


def run(mounted=False):
    header, proofs, gaps, margin = inputs(mounted)
    report = comparator()
    fit = decode(report, TOL)
    rival = comparator(1 / 6, -1 / 6)
    return dict(
        source=header,
        upper_recoil_sha256=proofs,
        v4=original(gaps),
        changed_grammar=dict(
            assumptions="dual weak labels, isolated matched contacts, signed load",
            needed_upper_below=margin,
            absolute_error=TOL,
            readings=report,
            fit=fit,
            conditional_margin=margin - fit["neutral_sum"] - fit["neutral_error"],
            offset_control=rival,
            offset_fit=decode(rival, TOL),
            disabled_fit=decode(comparator(enabled=False), TOL),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(run(parser.parse_args().mounted), indent=2, allow_nan=False))
