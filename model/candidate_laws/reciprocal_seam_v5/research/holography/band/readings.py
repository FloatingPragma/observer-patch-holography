"""Small-sphere booked signs. Separate the calibration, empirical rank and chart inference."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import exp, log, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.candidate import BOOKED_CELL
from model.executable_model.carrier import cell

from .acquire import CHARTS, HERE, IMAG, REAL
from .orientation import REVERSE, SIGN, calibration, report, signed


def positive(G):
    """Sylvester test, evaluated on exact rationals."""
    a, b, c = G[0]
    _, d, e = G[1]
    _, _, f = G[2]
    return (
        a > 0
        and a * d > b * b
        and a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d) > 0
    )


def slow_rational():
    """Within 5e-7 of the booked hand's spectral projector in operator norm."""
    I = np.eye(12, dtype=int)
    a = 5 * I - (2 * BOOKED_CELL.generator(cell())).astype(int)
    distance2 = (a @ a - 5 * I) // 2 - a
    opposite = np.ones_like(a) - I - a - distance2
    X = 5 * (I - opposite)
    Y = a - distance2
    assert np.array_equal(a @ X, 5 * Y) and np.array_equal(a @ Y, X)
    assert np.array_equal(X @ X + 5 * Y @ Y, 20 * X)
    assert np.array_equal(X @ Y + Y @ X, 20 * Y)
    assert np.trace(X) == 60 and np.trace(Y) == 0 and abs(Y).sum(axis=1).max() == 10
    root = F(2236068, 1000000)
    assert (root - F(1, 1000000)) ** 2 < 5 < root**2
    return (X + root * Y) / 20


def rank_certificate(counts, pilot):
    """Unknown means on the signed receiver menu. No chart matrix enters."""
    held = counts[1:25][:, IMAG][:, :, [0, 2]] - pilot
    means = pilot[:, :, 1] / pilot[:, :, 0]
    u, _, vt = np.linalg.svd((means[::2] - means[1::2]) * SIGN, full_matrices=False)
    orth = np.rint((u @ vt) * 10000).astype(int).tolist()
    W = np.array([[F(q, 10000) for q in row] for row in orth])
    I = np.eye(3, dtype=int)
    assert positive(I * F(1001, 1000) - W.T @ W)
    D = np.array([[F(int(k), int(n)) for n, k in row] for row in held])
    D = (D[::2] - D[1::2]) * SIGN
    C = W.T @ D
    S = (C + C.T) / 4
    assert positive(S - I * F(114, 1000))
    Cslow = W.T @ slow_rational() @ D
    Sslow = (Cslow + Cslow.T) / 4
    assert positive(Sslow - I * F(127, 1000))
    n = int(held[:, :, 0].min())
    assert n >= 336
    tail = 684 * exp(-2 * (0.110 * 5 / 6) ** 2 / (1.001 / 672))
    assert tail < 0.01
    return {
        "pilot": int(pilot[:, :, 0].sum()),
        "held": int(held[:, :, 0].sum()),
        "min_per_sign": n,
        "basis_times_10000": orth,
        "symmetric_observed": np.round(S.astype(float), 7).tolist(),
        "observed_min_above": 0.114,
        "projected": np.round(Sslow.astype(float), 7).tolist(),
        "projected_min_above": 0.126,
        "error": 0.110,
        "risk_below": 0.01,
        "rank": 3,
    }


def identify(candidates, n, k):
    """Conditional Hoeffding test vs closest of 120 registered pointed words."""
    loss = (n * candidates**2 - 2 * k * candidates).sum(axis=(1, 2))
    best = loss.argmin()
    d2 = (n * (candidates - candidates[best]) ** 2).sum(axis=(1, 2))
    gap = loss - loss[best] + d2
    excess = gap - np.sqrt(2 * d2 * log(120000))
    allowed = np.flatnonzero(excess < 1e-6)
    bad = excess[excess >= 1e-6]
    assert bad.min() > 1e-4
    return {
        "draws": int(n.sum()),
        "accepted": allowed.tolist(),
        "min_exclusion_margin": round(float(bad.min()), 5),
    }


def clock_bins(rows):
    """Two measured quadratures. The gap is in the supplied π/6 exposure units."""
    slow = (5 - sqrt(5)) / 2
    fast = (5 + sqrt(5)) / 2
    bounds = []
    for s in rows:
        n, c, t = s["counts"]
        phase = s["exposures"] * np.pi / 6

        def mean(gap, phase=phase):
            return 1 / 6 + np.array([np.cos(phase * gap), np.sin(phase * gap)]) / (
                4 * sqrt(3)
            )

        error = sqrt(log(32000) / (2 * n))
        observed = np.array([c, t]) / n
        bounds.append(
            [
                s["exposures"],
                *[
                    round(float(abs(observed - mean(gap)).max()), 8)
                    for gap in (slow, fast)
                ],
                round(error, 8),
            ]
        )
    assert all(slow_err < r for _, slow_err, _, r in bounds)
    assert any(fast_err > r for _, _, fast_err, r in bounds)
    return bounds


def analyze():
    data = (HERE / "counts.json").read_bytes()
    document = json.loads(data)
    record = document["level10"]
    table, perms, pin = calibration()
    probs = table[:, :, :, 1]
    counts = np.array(record["counts"])
    pilot = np.array(record["pilot"])
    result = {
        "counts_sha256": sha256(data).hexdigest(),
        "instrument_sha256": pin,
        "rank": rank_certificate(counts[0], pilot),
        "clock": clock_bins(record["clock"]),
    }
    # All pulse settings here are disjoint from the real and ordered checks.
    route = []
    control = var = 0.0
    for c, r in zip(CHARTS, counts, strict=True):
        cert = identify(
            probs[:, 1:25][:, :, IMAG], r[1:25][:, IMAG, 0], r[1:25][:, IMAG, 2]
        )
        raw = identify(table[:, :, :, 0], r[:, :, 0], r[:, :, 1])
        assert cert["accepted"] == [30, 31] and raw["accepted"] == [c]
        real = identify(
            probs[:, 1:25][:, :, REAL], r[1:25][:, REAL, 0], r[1:25][:, REAL, 2]
        )
        ordered = identify(
            probs[:, 25:][:, :, IMAG], r[25:][:, IMAG, 0], r[25:][:, IMAG, 2]
        )
        assert real["accepted"] == ordered["accepted"] == [30, 31]
        route.append(
            {"corrected": cert, "raw": raw, "held_real": real, "held_ordered": ordered}
        )
        p = probs[c, 25:][:, IMAG]
        q = p[REVERSE]
        n = r[25:][:, IMAG, 0]
        k = r[25:][:, IMAG, 2]
        control += float(((p - q) * (k - n * (p + q) / 2)).sum())
        var += float(((p - q) ** 2 * n).sum())
    width = sqrt(0.5 * var * log(2000))
    assert abs(control - var / 2) < width and abs(control + var / 2) > width
    result["routes"] = route
    result["order_score"] = [round(x, 6) for x in (control, var / 2, -var / 2, width)]
    calibration30 = report(table[30], perms[30])
    assert np.max(abs(signed(table[30, :, :, 1]) - signed(table[31, :, :, 1]))) < 1e-11
    for c in CHARTS:
        check = report(table[c], perms[c])
        assert check["map"] == calibration30["map"]
        assert np.allclose(check["half_turn"], calibration30["half_turn"])
    for obs in [*document["level1"]["examples"], *record["examples"]]:
        p, q = obs["mouths"]
        assert calibration30["map"][p] == q
    for level in ("level1", "level10"):
        for _, a, b, _ in document[level]["routes"]:
            assert calibration30["map"][a] == b
    result["calibration"] = calibration30
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    text = json.dumps(analyze(), indent=2) + "\n"
    if args.check:
        if (HERE / "results.json").read_text() != text:
            raise SystemExit("Certificate changed")
        print("Verified the signed rank, aperture, chart, order and hand comparisons.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
