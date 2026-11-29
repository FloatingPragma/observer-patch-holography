"""Weigh a winding on the returned source using an unpolarized input and two displacements."""

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from . import detector

HERE = Path(__file__).resolve().parent
SEEDS = (41473541, 41473543)
X_BASIS = np.array([[1, -1], [1, 1]], dtype=complex).T / np.sqrt(2)


def lag_data(z, mesh, k, rng):
    coin = np.diag([z, z.conjugate()]) / abs(z)
    q = 2 * np.pi * k / (mesh * detector.LENGTH)
    transfer = detector.returning_wave(coin, q, True)
    # A sign read after the first coin measures this basis before a complete pair.
    basis = coin.conj().T @ X_BASIS
    one = min(1.0, abs(z) ** 4)
    schedule = {}
    n = 1
    while n <= mesh * detector.TIME:
        block = basis.conj().T @ transfer @ basis
        returned = one ** (n + 1)
        joint = 0.5 * (abs(block.T) ** 2).ravel()
        prob = np.r_[joint / sum(joint) * returned, [(one - returned) / 2] * 2, 1 - one]
        schedule[str(n)] = rng.multinomial(detector.SHOTS, prob).tolist()
        transfer = transfer @ transfer
        n *= 2
    return schedule


def correlation(row):
    ll, lr, rl, rr = row[:4]
    n = ll + lr + rl + rr
    if n == 0:
        return None
    return (ll + rr - lr - rl) / n, detector.radius(n)


def paired_speed(scan):
    pair = {}
    for key in scan["1"]:
        values = [correlation(scan[s][key]) for s in ("-1", "1")]
        if all(v is not None for v in values):
            pair[int(key)] = tuple((a + b) / 2 for a, b in zip(*values, strict=True))
    for n, (a, err) in pair.items():
        if 2 * n not in pair or a + err >= 0.25:
            continue
        b, eb = pair[2 * n]
        u, w = 1 - a, 1 - b
        denominator = 4 * u - w
        delta = 4 * err + eb
        if denominator <= delta:
            continue
        v2 = 1 - 2 * u * u / denominator
        lo = 1 - 2 * (u + err) ** 2 / (denominator - delta)
        hi = 1 - 2 * (u - err) ** 2 / (denominator + delta)
        if 0 < lo <= v2 <= hi < 1:
            return n, [a, b], np.sqrt([lo, v2, hi])
    return None


def infer(scans, mesh):
    for k in detector.WINDINGS:
        found = paired_speed(scans[str(k)])
        if found is None:
            continue
        lag, correlations, (lo, v, hi) = found
        if 0.4 <= lo and hi <= 0.85:
            g = detector.read_mass(mesh, k, v, "current")[0]
            bounds = [detector.read_mass(mesh, k, x, "current")[0] for x in (hi, lo)]
            return {
                "winding": k,
                "lag_pairs": lag,
                "A_n_and_A_2n": correlations,
                "speed_magnitude": v,
                "speed_interval": [lo, hi],
                "rest_gap": g,
                "gap_interval": bounds,
            }
    raise ArithmeticError("Randomized source did not resolve a mass on the frozen menu")


def replay(charts, clocks, standard, check, clean, units, stop):
    raw, results, free = {}, {}, {}
    for lab, word, seed in zip("AB", clocks, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        banks, readings = {}, {}
        for chart, meshes in charts.items():
            for mesh, tags in meshes.items():
                for tag, z in tags.items():
                    key = f"{chart}/{mesh}/{tag}"
                    bank = {
                        str(k): {str(s): lag_data(z, mesh, s * k, rng) for s in (-1, 1)}
                        for k in detector.WINDINGS
                    }
                    measure = infer(bank, mesh)
                    measure["last_opportunity_at_lag_and_double"] = [
                        stop(word, 2 * (1 + t * measure["lag_pairs"])) for t in (1, 2)
                    ]
                    banks[key], readings[key] = bank, measure
        banks["free"] = {str(s): lag_data(1.0, 64, s, rng) for s in (-1, 1)}
        if paired_speed(banks["free"]) is not None:
            raise ArithmeticError("A massless guide triggered a massive-band fit")
        free[lab] = {
            "opposite_sign_pairs": sum(
                x[1] + x[2] for z in banks["free"].values() for x in z.values()
            ),
            "massive_branch": None,
        }
        parked = {}
        first = abs(charts["L13"][64]["terminal"]) ** 4
        for sign in (-1, 1):
            parked[str(sign)] = {}
            for lag in banks["free"][str(sign)]:
                both = first ** (int(lag) + 1)
                parked[str(sign)][lag] = rng.multinomial(
                    detector.SHOTS, [both, first - both, 1 - first]
                ).tolist()
        banks["parked"] = parked
        free[lab]["parked_returned_hold_pairs"] = sum(
            row[0] for series in parked.values() for row in series.values()
        )
        # All readings here are counts on independent launches of a randomized rail.
        anchor = readings["L12/64/middle"]
        for q in readings.values():
            q["physical"] = units(q, anchor, standard)
        raw[lab], results[lab] = banks, readings
    raw_text = json.dumps(raw, separators=(",", ":"), allow_nan=False).encode()
    report = {
        "schema": "oph.mv.unpolarized_motion.v1",
        "seeds": list(SEEDS),
        "protocol_sha256": hashlib.sha256(
            (HERE / "UNPOLARIZED_PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "base_motion_sha256": hashlib.sha256(
            (HERE / "results.json").read_bytes()
        ).hexdigest(),
        "counts_sha256": hashlib.sha256(raw_text).hexdigest(),
        "shots_per_lag": detector.SHOTS,
        "joint_signs_then_refusals": [
            "LL",
            "LR",
            "RL",
            "RR",
            "L then refused",
            "R then refused",
            "first refused",
        ],
        "parked_outcomes": ["hold then hold", "hold then refused", "first refused"],
        "family_error_probability": 0.01,
        "correlation_budget": detector.COMPARISONS,
        "motion": results,
        "free": free,
    }
    text = json.dumps(clean(report), indent=2, allow_nan=False) + "\n"
    pf, pr = HERE / "unpolarized_counts.json.gz", HERE / "unpolarized.json"
    if check:
        if pr.read_text() != text or gzip.decompress(pf.read_bytes()) != raw_text:
            raise SystemExit("Randomized-input position-increment records differ")
        print("Reproduced both displacement signs on the unpolarized preparation.")
    else:
        pf.write_bytes(gzip.compress(raw_text, mtime=0))
        pr.write_text(text)
