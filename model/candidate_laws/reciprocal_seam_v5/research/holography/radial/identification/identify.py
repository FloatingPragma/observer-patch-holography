"""Which scalar comparisons follow from the released v5 hand and angular probes?"""

import argparse
import json
from hashlib import sha256
from math import asin, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.candidate import BOOKED_CELL
from model.executable_model.carrier import cell

from ...band.acquire import HERE, IMAG, PIN
from ...band.orientation import GAIN, calibration, ordered_probabilities, signed
from ...band.readings import rank_certificate

RESULT = Path(__file__).with_name("result.json")
THETA = (5 - sqrt(5)) * pi / 12


def rounded(value):
    return round(float(value), 9)


def clocks(rows):
    """Fit the orientation of a lag from differences. Withhold both other settings."""
    z, err = {}, {}
    for r in rows:
        t = r["exposures"]
        n, c, s = r["counts"]
        assert n > 0 and 0 <= c <= n and 0 <= s <= n and (t >= 180) == r["arm"]
        z[t] = (c - 1j * s) / n
        err[t] = sqrt(log(32000) / n)
    assert len(rows) == 8 and sorted(z) == [96, 97, 98, 107, 180, 181, 182, 191]
    comparisons = []
    for i, j in [(96, 98), (97, 107)]:
        angles = []
        width = 0
        for arm in [0, 84]:
            a, b = i + arm, j + arm
            contrast = z[b] - z[a]
            radius = err[b] + err[a]
            if abs(contrast) <= radius:
                raise ValueError("arm contrast unresolved")
            width += asin(radius / abs(contrast))
            angles.append(contrast)
        u = angles[1] / angles[0]
        comparisons.append((np.angle(u), width, angles))
    v, r, _ = comparisons[0]
    w, s, (x, y) = comparisons[1]
    theory = np.exp(-84j * THETA)
    assert 0 < v - r < v + r < pi and abs(v - w) < r + s
    assert abs(np.angle(np.exp(1j * (w + v)))) > r + s
    assert abs(np.angle(theory) - v) < r and abs(np.angle(theory) - w) < s
    radius = sum(err[t] for t in (97, 107, 181, 191))
    assert abs(y - theory * x) < radius < abs(y - theory.conjugate() * x)
    return {
        "fit": [96, 98, 180, 182],
        "held": [97, 107, 181, 191],
        "lag": 84,
        "confidence_error_bound": 0.001,
        "fit_phase_and_radius": [rounded(v), rounded(r)],
        "held_phase_and_radius": [rounded(w), rounded(s)],
        "hand_phase": rounded(np.angle(theory)),
        "fourth_vs_second_separation_lower": round(
            2 * min(sin(v - r), sin(v + r)) - 1e-7, 7
        ),
        "held_raw_equal_gain": {
            "error": rounded(abs(y - theory * x)),
            "bound": rounded(radius),
            "opposite_error": rounded(abs(y - theory.conjugate() * x)),
        },
    }


def angular(record, table):
    """Predict a held angular order statistic from the singles and test a distinct axis swap."""
    counts = np.array(record["counts"])
    cert = rank_certificate(counts[0], np.array(record["pilot"]))
    x = signed(table[30, :, :, 1]) / GAIN
    assert np.allclose(signed(table[31, :, :, 1]) / GAIN, x)
    h = BOOKED_CELL.generator(cell())
    assert np.max(abs(h @ x - (6 * THETA / pi) * x)) < 1e-11
    assert np.max(abs(x.T @ x - 4 * np.eye(3))) < 1e-11
    K = x @ x.T
    axes = [i for i in range(12) if i < K[i].argmin()]
    assert len(axes) == 6
    p = ordered_probabilities(x)
    flip = np.arange(12)
    a, b = axes[:2]
    flip[[a, b]] = flip[[b, a]]
    c, d = K[a].argmin(), K[b].argmin()
    flip[[c, d]] = flip[[d, c]]
    q = ordered_probabilities(x[flip])
    n, _, k = counts[:, 25:, :, :].sum(axis=0)[:, IMAG, :].transpose(2, 0, 1)
    score = float(((p - q) * (k - n * (p + q) / 2)).sum())
    var = float((n * (p - q) ** 2).sum())
    width = sqrt(var * log(2000) / 2)
    assert abs(score - var / 2) < width < abs(score + var / 2)
    return (
        K,
        axes,
        {
            "port_lines": axes,
            "pilot": cert["pilot"],
            "held_signs": cert["held"],
            "slow_rank": cert["rank"],
            "held_ordered_draws": int(n.sum()),
            "swapped": [[int(a), int(c)], [int(b), int(d)]],
            "order_projection": list(map(rounded, [score, var / 2, -var / 2, width])),
        },
    )


def kernels(K, axes, lags):
    """Finite operator construction, conditional on a Gaussian ordered lift. No measured Wick outputs."""
    g = K[np.ix_(axes, axes)]
    I = np.eye(6)
    P = np.ones((6, 6)) / 6
    T = P / sqrt(2) + (I - P) * sqrt(5 / 4)
    assert np.allclose(g**2, 0.8 * I + 1.2 * P)
    assert np.allclose(T @ (g**2) @ T, I)
    L = BOOKED_CELL.generator(cell())
    embed = np.column_stack([(abs(K[:, i]) > 0.99) for i in axes]).astype(float)
    assert np.allclose(L @ embed, embed @ (3 * (I - P)))
    V = np.exp(-1j * THETA * np.outer(lags, np.arange(2, 9)))
    weights = np.linalg.pinv(V)[2]
    assert np.max(abs(weights @ V - np.eye(7)[2])) < 1e-10
    z = np.exp(-1j * THETA * np.asarray(lags))[:, None, None]

    def harmonic(data):
        return np.einsum("n,nij->ij", weights, data)

    assert np.max(abs(harmonic((g * z) ** 2))) < 1e-10
    assert np.max(abs(harmonic((g * z) ** 4) - g**4)) < 1e-10
    out = {}
    for name, pair in [("direct", g**2), ("whitened", T @ (g**2) @ T)]:
        H = g * z + pair * z**2
        A = harmonic(H**2)
        B = harmonic(H**4)
        assert np.max(abs(A - pair**2)) < 1e-10
        assert np.max(abs(B - g**4)) < 1e-10
        ratio = np.linalg.solve(A, B)
        assert np.max(abs(ratio.imag)) < 1e-10
        beta = float(ratio.real[0].sum())
        slope = float(ratio.real[0, 1]) * 2
        assert np.allclose(ratio, beta * I - slope * 3 * (I - P))
        out[name] = {
            "rank": int(np.linalg.matrix_rank(A)),
            "monopole": rounded(beta),
            "quadrupole": rounded(beta - 3 * slope),
            "relative_slope": rounded(slope / beta),
        }
    return {
        "conditional_only": True,
        "frequency_per_exposure": rounded(4 * THETA),
        "lags": lags,
        "harmonics": [2, 3, 4, 5, 6, 7, 8],
        "lag_gain_l1": rounded(abs(weights).sum()),
        "ratios_without_32pi_squared": out,
    }


def analyze():
    data = (HERE / "counts.json").read_bytes()
    doc = json.loads(data)
    assert doc["campaign_sha256"] == PIN
    record = doc["level10"]
    table, _, pin = calibration()
    K, axes, ang = angular(record, table)
    return {
        **{k: doc[k] for k in ["job", "release", "seed", "shot", "campaign_sha256"]},
        "level10_manifest_sha256": record["manifest_sha256"],
        "counts_sha256": sha256(data).hexdigest(),
        "calibration_sha256": pin,
        "angular": ang,
        "clock": clocks(record["clock"]),
        "calculated_sector": kernels(
            K, axes, [r["exposures"] for r in record["clock"]]
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(analyze(), indent=2) + "\n"
    if args.check:
        assert RESULT.read_text() == text
        print(
            "Level 10 hand, angular holdout and conditional harmonic comparison agree"
        )
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
