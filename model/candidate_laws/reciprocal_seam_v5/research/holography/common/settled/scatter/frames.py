"""Odd-sector readout through measured boost words and a reciprocal selection control."""

import json
from math import log, sqrt

import numpy as np

from ..skyboost import filters
from . import delivery, path
from . import shells as s

SEED = 202612171321
R = (0.5, 0.75)
M = 1 << 14
E = sqrt(2 * log(2 * 15 * s.WORDS / 1e-5) / s.SHOTS)


def extract(j):
    # Retain low bit j without distinguishing the high bit. The other
    # four seats are checked empty first and serve as interferometer arms.
    v = np.diag([int((i // 2) % 2 == j) for i in range(8)])
    splitter = filters.sky.analysis(0, "X")[0]
    for offset in (0, 4):
        sites = [offset + ((i + 2 * j) % 4) for i in range(4)]
        for op in splitter:
            v = path.walk(path.visit(sites[op], sites[op + 1])) @ v
    # One of two equivalent odd outputs per half. Check all other seats empty.
    picked = [1 + 2 * j, 5 + 2 * j]
    v = np.diag([int(i in picked) for i in range(8)]) @ v
    v = path.walk(path.visit(picked[0], 2) * 2 + path.visit(picked[1], 3) * 2) @ v
    return v[2:4]


def hardware(code):
    v = np.eye(8, dtype=complex)[:, 2:4]
    for op in code:
        if op in "hj":
            v[4 + int(op == "j")] = 0
        else:
            v = path.hardware()[0][2 + int(op)] @ v
    assert np.linalg.norm(v[4:]) < 1e-12
    return v[2:4]


def transform(u, f):
    g, *w = map(float, f.normal)
    w = np.array(w)
    z = u @ w
    h = g + z
    return (u + (1 + z[:, None] / (g + 1)) * w) / h[:, None], h


def theory(g, r):
    a = g * g - (g * g - 1) * r * r
    return [r**3 / a**2, r**3 / a**3, r**3]


def cuts(radius, weights):
    return [[float(w[radius <= r].sum() / w.sum()) for w in weights] for r in R]


def projection(u, f):
    g, *w = map(float, f.normal)
    w = np.array(w)
    x = u - (u @ w)[:, None] * w / (g * (g + 1))
    rad = np.linalg.norm(x, axis=1)
    return [float((rad <= r).mean() / g) if r * g < 1 else None for r in R]


def measured(rng, h, d, out):
    # Conditional on a sharp BD opening. Three independent stopped banks
    # of successful forward signals and a separate fixed-opportunity return.
    pf = d * h / 8
    inv = d / h
    primaries = rng.negative_binomial(3 * s.SHOTS, pf) + 3 * s.SHOTS
    counts = rng.binomial(s.SHOTS, np.clip((1 + out) / 2, 0, 1))
    radius = np.linalg.norm(2 * counts / s.SHOTS - 1, axis=1)
    assert abs(radius - np.linalg.norm(out, axis=1)).max() < sqrt(3) * E
    forward = rng.binomial(M, pf)
    returned = rng.binomial(forward, np.clip(inv, 0, 1))
    # Four independently heralded copies per group. Count a success only
    # for four positive returns. No radius or calculated gain selects a word.
    offers = rng.negative_binomial(4 * M, pf) + 4 * M
    corrected = rng.binomial(M, np.clip(inv, 0, 1) ** 4)
    n = int(primaries.sum() + M * s.WORDS + offers.sum())
    return 2 * counts / s.SHOTS - 1, {
        "sign_offers": int(primaries.sum()),
        "sign_plus": counts.sum(axis=0).tolist(),
        "fixed_offers": M * s.WORDS,
        "forwards": int(forward.sum()),
        "returns": int(returned.sum()),
        "group_offers": int(offers.sum()),
        "groups": M * s.WORDS,
        "four_returns": int(corrected.sum()),
        "total_BD_offers": n,
        "stock_misses": [
            int(rng.negative_binomial(n, min(1.0, row[-1])))
            for row in path.hardware()[2]
        ],
        "cut_masses": cuts(radius, [returned, forward, corrected]),
        "cuts_minus": cuts(radius + sqrt(3) * E, [returned, forward, corrected]),
        "cuts_plus": cuts(radius - sqrt(3) * E, [returned, forward, corrected]),
    }


def run():
    data = delivery.check()
    u, _ = delivery.schedule()
    rng = np.random.default_rng(SEED)
    for j in (0, 1):
        delivery.close(extract(j), -1j * path.BASIS.T[[j, j + 2]] / sqrt(2))
    rows = []
    rest = None
    for gentle in (True, False):
        group = list(filters.survey(gentle))
        for f in group:
            assert filters.certify(f)
            g = float(f.normal[0])
            d = float(f.gain)
            gate = hardware(f.code)
            delivery.close(gate, f.target)
            back = next((x for x in group if tuple(-i for i in f.b) == x.b), None)
            gain = d if back else d / 4
            delivery.close(
                hardware(back.code if back else f.back) @ gate, np.eye(2) * gain
            )
            out, h = transform(u, f)
            rad = np.linalg.norm(out, axis=1)
            row = {
                "a": f.a,
                "b": list(f.b),
                "d": str(f.gain),
                "gamma": str(f.normal[0]),
                "return_probability_BD": gain**2 / 8,
                "each_inverse_prefactor": gain**2 / d,
                "visible": [g * r < 1 for r in R],
                "ideal": [theory(g, r) for r in R],
                "word_masses": cuts(rad, [np.ones(len(h)), h, h**-4]),
            }
            if (gentle and not any(f.b)) or f.b[:2] == (0, 0) and f.b[-1]:
                signs, row["measured"] = measured(rng, h, d, out)
                if not any(f.b):
                    rest = signs
            assert rest is not None
            row["ellipsoid_from_rest_signs"] = projection(rest, f)
            rows.append(row)
    bounds = {}
    for g in ("1", "5/4", "5/3"):
        estimates = []
        for row in rows:
            if row["gamma"] != g or "measured" not in row:
                continue
            counts = row["measured"]
            delta = sqrt(log(20 / 1e-5) / (2 * counts["returns"]))
            estimates.append(
                [counts["cuts_minus"][0][0] - delta, counts["cuts_plus"][0][0] + delta]
            )
        bounds[g] = np.mean(estimates, axis=0).tolist()
    pressure = {}
    for name, g in (("5/4", 1.25), ("5/3", 5 / 3)):
        pressure[name] = [
            ((bounds[name][i] / bounds["1"][1 - i]) - g * g) / (g * g - 1)
            for i in (0, 1)
        ]
    return {
        "intervals_at_half": bounds,
        "conditional_Pzz_over_rho": pressure,
        "manifest": data["manifest"],
        "extract": data["extract"],
        "seed": SEED,
        "words": s.WORDS,
        "word_seed": s.SEED,
        "signs": s.SHOTS,
        "trials": M,
        "sign_radius_error": sqrt(3) * E,
        "cuts": list(R),
        "columns": ["return", "single", "four_conditional_returns"],
        "frames": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
