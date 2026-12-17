"""Directional counters on a blinded release, decoded without a location template."""

import json
from itertools import combinations
from math import exp, log, sqrt

import numpy as np

from .registration import HERE, digest

C = 1 / sqrt(5)
U = sqrt((1 + C) / 2)
RISK = 0.0005
NREAD = 4 * (55 + 2 * 11 * 3 + 2 * 11 * 3 * 2 * 2)
SCALE = np.array(
    [
        [1 / (2 * U), 1 / (1 - C), 0],
        [1 / (2 * U), -1 / (1 - C), 0],
        [0, -2 * C / (1 - C), 1],
    ]
)
SITE = "GABCDEHJKLF"


def saved(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def units(raw):
    lam, cap = raw["poisson"]
    E = raw["energy"]
    eps = sqrt(2 * log(2 * NREAD / RISK) / raw["shots"]) + 1e-10
    tail = 10 * exp(cap - lam - cap * log(cap / lam))
    assert tail < 1e-39
    t = np.arange(1, 4) / 4
    s = E * (t / U + np.sqrt(1 - t * t)) / lam
    gain = np.exp(10 * lam * (np.sqrt(1 - s * s) - 1))
    return E, eps, gain


def design(Z, E):
    q = E * np.sqrt(1 - (np.arange(1, 4) / 4) ** 2)
    A = Z.mean(axis=-1)
    B = (Z[:, :, 0] - Z[:, :, 1]) / (2j * q)
    selected = np.column_stack([A, B[:, 1:]])
    F = np.column_stack(
        [
            np.ones(len(Z)),
            np.stack([selected.real, selected.imag], axis=-1).reshape(len(Z), 10),
        ]
    )
    return F, B[:, 0]


def decode(cal, moving, E, eps, gain):
    # Determine eleven population coordinates directly in signal space.
    # No locations, graph, charge histogram or priorities enter this step.
    def normalize(x):
        return (x[:, :, :, 0] + 1j * x[:, :, :, 1]) / gain[None, :, None]

    Z, Y = normalize(cal), normalize(moving)
    D, unused = design(Z, E)
    data, held = design(Y, E)
    q = E * np.sqrt(1 - (np.arange(1, 4) / 4) ** 2)
    err = np.r_[0, np.repeat(np.r_[eps / gain, eps / gain[1:] / q[1:]], 2)]
    singular = np.linalg.svd(D, compute_uv=False)[-1] - sqrt(11) * np.linalg.norm(err)
    assert singular > 0.1
    M = np.linalg.inv(D)
    p = data @ M
    delta = 2 * err @ abs(M) + 1e-10
    assert (p >= -delta).all()
    # The first normal coefficient was withheld. Bound both quadratures.
    extra = float(np.max(abs(held - p @ unused)))
    radius = 2 * sqrt(2) * eps / (gain[0] * q[0]) + delta @ abs(unused)
    assert extra < radius
    return Z, {
        "weights": p.tolist(),
        "error": delta.tolist(),
        "singular_lower": float(singular),
        "held_B1": extra,
        "held_B1_bound": float(radius),
    }


def geometry(signs, moving, dist, eps):
    x = 10 * signs @ SCALE
    m = 10 * moving @ SCALE
    radius = 10 * eps * np.linalg.norm(abs(SCALE).sum(axis=0))
    pairs = list(combinations(range(11), 2))
    Q = np.zeros((11, 11))
    for (i, j), a in zip(pairs, dist, strict=True):
        Q[i, j] = Q[j, i] = 300 * a
    E = 300 * eps
    error = abs(Q - ((x[:, None, :] - x[None, :, :]) ** 2).sum(axis=2))
    assert np.all(
        error
        <= E
        + 4 * radius * (radius + np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1))
    )
    # The three-leg Gram uses only random equal-sign counts, independent
    # of the directional detector and the supplied polarization basis.
    H = Q[np.ix_([0, 1, 2, 7], [0, 1, 2, 7])]
    B = (H[0, 1:, None] + H[0, None, 1:] - H[1:, 1:]) / 2
    # Centre before bounding errors. The four-site squared-distance error
    # has absolute row sum at most 3 E and the projection has norm one.
    H0 = np.eye(4) - 0.25
    eig = float(np.linalg.eigvalsh(-H0 @ H @ H0 / 2)[1]) - 1.5 * E
    assert eig > 0
    st = np.diff(m, axis=0)
    low = np.linalg.svd(st, compute_uv=False)[-1] - 2 * sqrt(10) * radius
    assert low > 0
    return {
        "x": x.tolist(),
        "means": m.tolist(),
        "radius": float(radius),
        "squared": Q.tolist(),
        "squared_error": E,
        "squared_mismatch": float(error.max()),
        "anchor_gram_lower": eig,
        "motion_lower": float(low),
        "GBAJ_volume": float(sqrt(np.linalg.det(B)) / 6),
    }


def forecast(Z, E, eps, gain):
    # Open site identities for the three-height comparison only after decoding.
    s = np.r_[0, 1, 2, 3, 4, 5, 6, 1, 2, 4, 5]
    n = np.arange(1, 4)
    R = Z * np.exp(-2j * np.pi * np.outer(s, n) / 7)[:, :, None]
    q = E * np.sqrt(1 - (n / 4) ** 2)
    a = q * C
    t = 2 * np.cos(a)
    b = np.sin(q + a) / np.sin(a)
    d = -np.sin(q) / np.sin(a)
    sigma = sqrt(2) * eps / gain
    jerr = np.max(abs(R[7] + R[0] - t[:, None] * R[1]), axis=-1)
    kerr = np.max(abs(R[[8, 9]] - b[:, None] * R[0] - d[:, None] * R[1]), axis=(0, 2))
    jbound = (2 + abs(t)) * sigma
    kbound = (1 + abs(b) + abs(d)) * sigma
    phase = np.exp(4j * np.pi * n / 7)
    ratio = np.max(abs((Z[9] - Z[4]) - phase[:, None] * (Z[8] - Z[2])), axis=1)
    assert np.all(kerr < kbound) and np.all(ratio < 4 * sigma)
    # Local width from G,A,J with frequency omitted. Real least-squares
    # coefficient for two complex signs. Enclose the true phase on (0,pi).
    tfit = np.sum((R[0] + R[7]) * R[1].conj(), axis=1).real / np.sum(
        abs(R[1]) ** 2, axis=1
    )
    tdev = 4 * sqrt(2) * sigma / np.linalg.norm(R[1], axis=1)
    lo = np.arccos(np.clip((tfit + tdev) / 2, -1, 1)) / C
    hi = np.arccos(np.clip((tfit - tdev) / 2, -1, 1)) / C
    return {
        "J_error": jerr.tolist(),
        "J_bound": jbound.tolist(),
        "KL_error": kerr.tolist(),
        "KL_bound": kbound.tolist(),
        "equal_projection_error": ratio.tolist(),
        "equal_projection_bound": (4 * sigma).tolist(),
        "conditional_q": np.column_stack([lo, hi]).tolist()
        if (jerr <= jbound).all()
        else None,
    }


def process(row, shots, E, eps, gain):
    counts = {key: 2 * np.array(f, dtype=float) / shots - 1 for key, f in row.items()}
    Z, inverse = decode(counts["calibrated"], counts["unknown"], E, eps, gain)
    chart = geometry(counts["single"], counts["moving"], counts["ranges"], eps)
    check = forecast(Z, E, eps, gain)
    return {"modes": inverse, "geometry": chart, "three_heights": check}


def verify(sets, raw):
    # Reserved independent terminal histograms and the older material survey.
    held = saved("rail_blind")
    r = saved("rail_motion")
    assert raw["blind_sha256"] == digest(HERE / "rail_blind.json")
    assert (
        raw["signals_sha256"]
        == r["inputs"]["rail_signals.json"]
        == held["signals_sha256"]
    )
    assert raw["guide"] == r["guide"] == held["guide"]
    eps = sqrt(log(2 * 242 / RISK) / (2 * held["shots"])) + 1e-10
    target = np.array(r["survey"]["ranges"]) ** 2
    reports = {}
    for role, banks in sets.items():
        for name, data in banks.items():
            g = data["geometry"]
            exact = np.array(held["panels"][name]["held"]) / held["shots"]
            delta = abs(np.array(data["modes"]["weights"]) - exact)
            assert (delta < np.array(data["modes"]["error"]) + eps).all()
            X = np.array(g["x"])
            err = np.max(np.linalg.norm(exact @ X - g["means"], axis=1))
            bound = 2 * g["radius"] + eps * np.linalg.norm(X, axis=1).sum()
            assert err < bound
            mismatches = abs(np.array(g["squared"]) - target) > g["squared_error"]
            failed = [
                SITE[i] + SITE[j]
                for i, j in combinations(range(11), 2)
                if mismatches[i, j]
            ]
            assert failed == ([] if role == "outward" else ["JK", "JL", "KF", "LF"])
            z = data["three_heights"]
            if role == "outward":
                q = raw["energy"] * np.sqrt(1 - (np.arange(1, 4) / 4) ** 2)
                lo, hi = np.array(z["conditional_q"]).T
                assert np.all((lo < q) & (q < hi))
            else:
                assert np.all(np.array(z["J_error"]) > z["J_bound"])
            data["reserved"] = {
                "max_frequency_difference": float(delta.max()),
                "mean_mismatch": float(err),
                "mean_bound": float(bound),
                "failed_outward": failed,
            }
        p, q = [t["geometry"] for t in banks.values()]
        check = {}
        for key in ("x", "means"):
            dev = np.linalg.norm(np.array(p[key]) - q[key], axis=1).max()
            assert dev <= p["radius"] + q["radius"]
            check[key] = float(dev)
        reports[role] = check
    return reports, eps


def make():
    raw = saved("rail_dials")
    E, eps, gain = units(raw)
    runs = {
        mode: {
            panel: process(obs, raw["shots"], E, eps, gain) for panel, obs in d.items()
        }
        for mode, d in raw["panels"].items()
    }
    alignment, e = verify(runs, raw)
    return {
        "scope": "2a to 2b. Angular counters on stopped copies. Programmed exposures, no time dispersion inferred.",
        "source": {
            k: raw[k] for k in ("run", "seed", "manifest_sha256", "release", "guide")
        },
        "inputs": {
            k: digest(HERE / k)
            for k in ("rail_dials.json", "rail_blind.json", "rail_motion.json")
        },
        "shots": raw["shots"],
        "gain": gain.tolist(),
        "raw_error": eps,
        "frequency_error": e,
        "added_risk": 2 * RISK,
        "alignment": alignment,
        "panels": runs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
