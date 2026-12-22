"""Paired work deliveries from enrolled cell material to matched external instruments."""

import argparse
import gzip
import hashlib
import json
from math import sqrt
from pathlib import Path

import numpy as np

from experiment import (
    HERE,
    REFERENCE,
    EDGES,
    MATCH,
    SPINS,
    FAMILY_LOG,
    candidate,
    sharp,
)

N = 2**43
# Local record indices are (incident rung, comparison sign, remaining rung, collected rung).
EVENTS = [(0, 1, 0, 0)] + [
    (k, sign, k - d, d) for k in (1, 2) for sign in (1, -1) for d in (0, k)
]
DEPOSIT = np.array([e[3] for e in EVENTS])
MODES = ("retained", "separate", "cold")


def probabilities(edge, sector, mode):
    """Contract each ordered sign branch on incident, remaining and collected levels."""
    gamma, delta = candidate.cell_seam_terms(edge)
    sl = slice(3 * sector, 3 * sector + 3)
    _, basis = np.linalg.eigh((1j * sqrt(2) * gamma + 2 * delta)[sl, sl])
    # Positive energy follows the -phase convention. Reverse the generator ordering.
    basis = basis[:, ::-1]
    line = sharp(edge, sector)[0][::-1]
    if mode == "cold":
        line = np.array([1.0, 0.0, 0.0])
    # Both ports have the same polarized axis on each enrolled matched seam.
    assert np.array_equal(
        np.argmin(abs(candidate.port_vectors()[0][list(edge)]), axis=1),
        np.repeat(np.argmin(abs(candidate.port_vectors()[0][edge[0]])), 2),
    )
    out = {}
    for k, weight in enumerate(line):
        initial = np.outer(basis[:, k], basis[:, 0])
        for sign in (1, -1):
            branch = (initial + sign * initial.T) / 2
            if mode == "separate":
                branch = np.linalg.norm(branch) * initial
            unitary = sum(candidate.seam_kraus(edge, 0 if sign == 1 else sqrt(2)))[
                sl, sl
            ]
            final = basis.conj().T @ (unitary @ branch @ unitary.T) @ basis.conj()
            for j, d in np.ndindex(3, 3):
                key = (k, sign, j, d)
                p = float(weight * abs(final[j, d]) ** 2)
                if key not in EVENTS:
                    assert p < 1e-24
                else:
                    out[key] = p
    p = np.array([out.get(key, 0) for key in EVENTS])
    assert abs(sum(p) - 1) < 1e-13
    if mode == "retained":
        assert abs(p @ DEPOSIT - 0.5) < 1e-13
    else:
        assert p @ DEPOSIT < 1e-24
        p[DEPOSIT != 0] = 0
    return p


def acquire():
    raw_bytes = (REFERENCE / "records.json.gz").read_bytes()
    raw = json.loads(gzip.decompress(raw_bytes))
    clock_bytes = (HERE / "records.json.gz").read_bytes()
    clock = json.loads(gzip.decompress(clock_bytes))
    assert clock["source_sha256"] == hashlib.sha256(raw_bytes).hexdigest()
    from experiment import normalized

    idx = np.flatnonzero(MATCH)
    sources = [
        p
        for p in raw["panels"]
        if p["source"] in ("ordinary", "fixed_volume", "fair_sign")
        and abs(p["a"]) in (0, 1 / 32)
    ]
    assert len(sources) == 5
    scores = (SPINS[:, EDGES[idx, 0]] * SPINS[:, EDGES[idx, 1]]).mean(1)
    raw_records, summary = [], []
    for seed, standard in zip((261223, 261227), clock["stations"], strict=True):
        rng = np.random.default_rng(seed)
        tables, rows = [], []
        calibrated = np.array(
            [[normalized(standard["standards"][e][s]) for s in (0, 1)] for e in idx]
        )
        for panel in sources:
            counts = np.array(panel["retained"])
            n = counts.sum()
            for mode in MODES if panel["source"] == "ordinary" else ("retained",):
                bank = []
                for e in idx:
                    i, j = EDGES[e]
                    categories = 2 * ((np.arange(4096) >> i) & 1) + (
                        (np.arange(4096) >> j) & 1
                    )
                    tag = np.bincount(categories, weights=counts, minlength=4) / n
                    p = [probabilities(tuple(EDGES[e]), s, mode) for s in (0, 1)]
                    joint = np.array(
                        [
                            tag[2 * s + t] * np.outer(p[s], p[t])
                            for s, t in np.ndindex(2, 2)
                        ]
                    )
                    draws = rng.multinomial(N, joint.ravel()).reshape(joint.shape)
                    assert draws.sum() == N
                    bank.append(draws)
                records = np.array(bank)
                # Keep sector weights separate until forming held-minus-ordinary.
                first = (records * DEPOSIT[None, None, :, None]).sum(axis=(2, 3)) / N
                second = (records * DEPOSIT[None, None, None, :]).sum(axis=(2, 3)) / N
                prod = (records * np.outer(DEPOSIT, DEPOSIT)).sum(axis=(2, 3)) / N
                base = (first, second, prod)
                if panel["source"] == "ordinary" and mode == "retained":
                    ordinary = base
                    m0 = counts @ scores / n
                    n0 = n
                tables.append(
                    {
                        "name": panel["source"],
                        "a": panel["a"],
                        "arm": mode,
                        "joint": records.tolist(),
                    }
                )
                additive, corr, predictor = np.zeros(2), np.zeros(2), np.zeros(2)
                gross = 0

                def bounds(x, lo, hi):
                    return np.sort([lo * x, hi * x])

                difference = [v - b for v, b in zip(base, ordinary, strict=True)]
                for d in range(6):
                    for g in range(4):
                        s, t = divmod(g, 2)
                        sl, sh = calibrated[d, s]
                        tl, th = calibrated[d, t]
                        gross += (
                            first[d, g] * (sl + sh) + second[d, g] * (tl + th)
                        ) / 12
                        additive += (
                            bounds(difference[0][d, g], sl, sh) / 6
                            + bounds(difference[1][d, g], tl, th) / 6
                        )
                        corr += bounds(difference[2][d, g], sl * tl, sh * th) / 6
                    low = calibrated[d, 0, 0] - calibrated[d, 1, 1]
                    high = calibrated[d, 0, 1] - calibrated[d, 1, 0]
                    dm = counts @ scores / n - m0
                    # Exact population identity uses fair single-port marginals.
                    dmerr = sqrt(2 * FAMILY_LOG / n) + sqrt(2 * FAMILY_LOG / n0)
                    coeff = np.array([low**2, high**2]) / 16
                    predictor += (
                        np.array(
                            [
                                np.min(np.outer(coeff, [dm - dmerr, dm + dmerr])),
                                np.max(np.outer(coeff, [dm - dmerr, dm + dmerr])),
                            ]
                        )
                        / 6
                    )
                # All original offers, observed covariance/product; propagate differences
                # on the small empirical contrasts with common calibration uncertainty.
                h = float(calibrated.max())
                # Two independent panels, four sector pairs. Summing bounds remains
                # valid on all six seams. Source-word resampling error also contributes.
                r = sqrt(FAMILY_LOG / (2 * N))
                source_r = sqrt(FAMILY_LOG / (2 * n)) + sqrt(FAMILY_LOG / (2 * n0))
                additive += [-1, 1] * np.array(2 * 4 * 4 * h * r + 4 * h * source_r)
                corr += [-1, 1] * np.array(2 * 4 * 4 * h * h * r + 4 * h * h * source_r)
                if mode == "retained":
                    assert additive[0] <= 0 <= additive[1]
                    if panel["source"] == "fixed_volume":
                        assert (
                            corr[0] * corr[1] > 0
                            and corr[0] <= predictor[1]
                            and predictor[0] <= corr[1]
                        )
                    if panel["source"] == "fair_sign":
                        assert corr[0] <= 0 <= corr[1]
                else:
                    assert gross == 0
                rows.append(
                    {
                        "source": panel["source"],
                        "a": panel["a"],
                        "arm": mode,
                        "mean_work_export_per_pair": gross,
                        "additive_change": additive.tolist(),
                        "joint_product_change": corr.tolist(),
                        "word_predicted_joint_change": predictor.tolist(),
                    }
                )
        raw_records.append({"seed": seed, "tables": tables})
        summary.append(rows)
    return {
        "source_sha256": clock["source_sha256"],
        "ramsey_sha256": hashlib.sha256(clock_bytes).hexdigest(),
        "events": EVENTS,
        "offers_per_pair": N,
        "labs": raw_records,
    }, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw, result = acquire()
    for name, obj in (
        ("transport_counts.json.gz", raw),
        ("transport_results.json", result),
    ):
        path = HERE / name
        text = json.dumps(obj, indent=2 if name.endswith(".json") else None)
        if args.write:
            path.write_bytes(
                (text + "\n").encode()
                if name.endswith(".json")
                else gzip.compress(text.encode(), mtime=0)
            )
        else:
            record = path.read_bytes()
            assert json.loads(
                record if name.endswith(".json") else gzip.decompress(record)
            ) == json.loads(text)
    print(json.dumps([lab[3] for lab in result], indent=2))
