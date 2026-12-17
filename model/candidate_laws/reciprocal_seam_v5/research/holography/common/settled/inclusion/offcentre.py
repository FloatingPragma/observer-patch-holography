"""One ticket and one transmitted record for every calibrated hemisphere ball."""

import itertools
import json
from hashlib import sha256
from math import acos, asin, atan, cos, floor, fsum, log, log2, pi, sin, sqrt

import numpy as np

from ..scatter import path, radii
from ..scatter import redistribution as reg
from . import journal

SEED = 202612171520
M = 1 << 30
N = reg.N
T = 1 << 12
RANK = 1 << 20
D = reg.HALF
CELLS = ("plus", "minus")
X = log(3e6 / 1e-6)
ROOT = "hemisphere"
AZ = np.array([1, 1, 0]) / sqrt(2)
TARGET = np.stack([np.r_[1 / sqrt(2), i * AZ / sqrt(2)] for i in (1, -1)])


def design():
    north = np.array([1.0, 0, 0, 0])
    balls = {}
    for i, name in enumerate(CELLS):
        c = TARGET[i]
        for j in (8, 6):
            balls[f"{name}_pi_{j}"] = (c, pi / j)
        balls[f"{name}_bridge"] = ((north + c) / np.linalg.norm(north + c), 5 * pi / 16)
    balls["oblique"] = (np.array([cos(pi / 16), sin(pi / 16), 0, 0]), 3 * pi / 8)
    balls["origin"] = (north, pi / 3)
    balls["enclosing"] = (north, 11 * pi / 24)
    balls[ROOT] = (north, pi / 2)
    return balls


def bearing(rng, u):
    records = [reg.signs(rng, x, 0.25) for x in u]
    return records, np.array([r["observed"] for r in records])


def calibration(rng):
    cells, forecast, lifted = [], [], []
    for i, name in enumerate(CELLS):
        u = reg.projected(radii.BALANCED[name])
        journal.close(u, TARGET[i, 1:])
        seq = radii.BALANCED[name]
        initial = reg.echo.basis(reg.echo.COMPLEMENT)
        arrived, _ = radii.register(name)
        back = reg.echo.strip(journal.phase.reverse(seq)) @ arrived
        journal.close(back, initial @ np.diag([-1j, -1j, 1]))
        a, observed = bearing(rng, u)
        b, toward = bearing(rng, u)
        clocks = [reg.clock(rng, x, 0.25) for x in u]
        n = sqrt(2 * (sum(c["rate"] ** 2 for c in clocks) - 1))
        assert 0 < n < 1
        # Clock pilot fixes the height. The three signs fix the bearing.
        x = np.r_[n, sqrt(1 - n * n) * toward / np.linalg.norm(toward)]
        lifted.append(x)
        # Forecast from a separate sign bank and the price detector.
        y = np.r_[sqrt(1 - observed @ observed), observed]
        prices = [reg.price(rng, 0.5 + t * (1 - 2 * i)) for t in (-D, D)]
        flux = (prices[1]["inferred"] - prices[0]["inferred"]) / (4 * D)
        forecast.append((y, flux))
        cells.append(
            {
                "name": name,
                "signs": a,
                "controller_signs": b,
                "clocks": clocks,
                "prices": prices,
                "forecast_point": y.tolist(),
                "forecast_flux": flux,
                "controller_point": x.tolist(),
            }
        )
    return cells, forecast, np.array(lifted)


def pilot(rng, balls):
    # Shared first-hit tape on CX. The hardware check also verifies
    # survival of the reference A for every registered visit.
    stops = {}
    for r in {r for _, r in balls.values() if r < pi / 2}:
        target = (1 - sin(r)) / (1 + sin(r))
        j = floor(-log2(target))
        ranks = round(2 * (1 - 2**j * target) * RANK)
        stops.setdefault(j, []).append((ranks, r))
    v = journal.phase.I[:, [2, 3]]
    alive = [N]
    stops_log = []
    measured = {pi / 2: pi / 2}
    for j in range(max(stops) + 1):
        v = journal.phase.pulse((3,)) @ v
        journal.close(abs(v[4]) ** 2, [0.0, 2.0 ** (-1 - j)])
        v[4] = 0
        journal.close((abs(v) ** 2).sum(axis=0), [1, 2.0 ** (-1 - j)])
        lost = int(rng.binomial(alive[-1], 0.5))
        removed = prev = 0
        for ranks, angle in sorted(stops.get(j, [])):
            removed += int(rng.binomial(lost - removed, (ranks - prev) / (RANK - prev)))
            s = (alive[-1] - removed) / N
            measured[angle] = asin((1 - s) / (1 + s))
            stops_log.append(
                {
                    "radius": angle,
                    "step": j,
                    "rank": ranks,
                    "removed": removed,
                    "survival": s,
                    "measured": measured[angle],
                }
            )
            prev = ranks
        alive.append(alive[-1] - lost)
    return measured, {
        "C_survivors": alive,
        "stops": stops_log,
        "rank_bits": 20 * N,
        "CX_checks": sum(alive[:-1]) + N * (len(alive) - 1),
    }


def weight(x, c, r):
    if r == pi / 2:
        assert c[0] == 1
        return 1.0
    b = max(0.0, (c @ x - cos(r)) / (x[0] * sin(r)))
    assert b <= 1 + 1e-13
    return float(b)


def tickets(x, c, r):
    # Compare the actual pilot and sign readings to a single private
    # midpoint ticket. Every ball uses exactly the same ordering.
    j = np.arange(T)
    s = ((1 - sin(r)) / (1 + sin(r))) if r != pi / 2 else 0.0
    admitted = (1 + s) * (c @ x) - 2 * sqrt(s) >= (1 - s) * x[0] * (j + 0.5) / T
    assert np.all(np.diff(admitted.astype(int)) <= 0)
    n = int(admitted.sum())
    assert abs(weight(x, c, r) - n / T) <= 0.5 / T + 1e-12
    return n


def first_angle(x, c, j):
    # Exact inverse crossing on the same ticket. A value above the largest
    # allowed aperture means no disclosure at this centre.
    z = x[0] * (j + 0.5) / T
    return atan(z) + acos(float(np.clip((c @ x) / sqrt(1 + z * z), -1, 1)))


def first_hits(cuts, samples):
    rows = {}
    for k in CELLS:
        first = cuts[k + "_pi_8"]
        second = cuts[k + "_pi_6"]
        hits = []
        for i in range(2):
            bounds = [0, first[i], second[i], T]
            p = np.diff(bounds) / T
            banks = []
            for a in samples:
                counts = np.array(
                    [int(a[i, u:v].sum()) for u, v in itertools.pairwise(bounds)]
                )
                assert abs(counts / M - p).max() < sqrt(X / (2 * M))
                banks.append(counts.tolist())
            hits.append({"probabilities": p.tolist(), "samples": banks})
        rows[k] = hits
    return rows


def limits(pred, c, r):
    # Independent sign and price forecast. Bound the source direction
    # and its hemisphere height before the positive-part operation.
    e = sqrt(X / (2 * N))
    lo = hi = 0
    for x, w in pred:
        a = x[1:]
        nlo = sqrt(1 - np.sum((abs(a) + 2 * e) ** 2))
        nhi = sqrt(1 - np.sum(np.maximum(abs(a) - 2 * e, 0) ** 2))
        if r == pi / 2:
            weights = (1.0, 1.0)
        else:
            dotlo = c[0] * nlo + c[1:] @ a - 2 * e * sum(abs(c[1:]))
            dothi = min(1, c[0] * nhi + c[1:] @ a + 2 * e * sum(abs(c[1:])))
            weights = (
                max(0, dotlo - cos(r)) / (nhi * sin(r)),
                min(1, max(0, dothi - cos(r)) / (nlo * sin(r))),
            )
        options = [z * b for z in (w - 2 * e / D, w + 2 * e / D) for b in weights]
        lo += min(options)
        hi += max(options)
    return [float(log(2) * lo), float(log(2) * hi)]


def order(balls):
    return {
        (a, b)
        for a, (u, r) in balls.items()
        for b, (v, s) in balls.items()
        if a != b and acos(float(np.clip(u @ v, -1, 1))) + r <= s + 1e-12
    }


def distribution(t):
    p = np.array([0.5 + t, 0.5 - t])
    return np.array([[x / 2, x / 2, 1 - x] for x in p])


def draw(rng, t):
    return np.array(
        [rng.multinomial(M, np.tile(p / T, T)).reshape(T, 3) for p in distribution(t)]
    )


def project(table, cut):
    blocks = [table[i, :j].reshape(-1) for i, j in enumerate(cut) if j]
    hidden = sum(table[i, j:].sum() for i, j in enumerate(cut))
    if sum(cut) < 2 * T:
        blocks.append(np.array([hidden]))
    return np.concatenate(blocks)


def error(obs, p):
    n = 2 * M
    e = np.sqrt(2 * p * (1 - p) * X / n) + 2 * X / (3 * n)
    assert np.all(abs(obs - p) <= e)
    lin = log(p.max() / p.min()) * sqrt(X / (2 * n))
    assert abs((obs - p) @ np.log(p)) <= lin
    return float(lin + (e * e / p).sum())


def summarize(cut, samples):
    # Every disclosure carries its ticket, label and program.
    model = [
        project(np.repeat(distribution(t)[:, None, :], T, axis=1) / (2 * T), cut)
        for t in (-D, D)
    ]
    obs = [project(a, cut) / (2 * M) for a in samples]

    def slope(x):
        return (fsum(x[0] * np.log(x[0])) - fsum(x[1] * np.log(x[1]))) / (2 * D)

    theoretical = log(2) * (cut[0] - cut[1]) / (2 * T)
    journal.close(slope(model), theoretical)
    width = sum(error(a, b) for a, b in zip(obs, model, strict=True)) / (2 * D)
    assert abs(slope(obs) - theoretical) < width
    # Conditional linear response against the frozen reference. Only the
    # active-vs-blank bit of a disclosed record contributes to the slope.
    active = [sum(a[i, :j, :2].sum() for i, j in enumerate(cut)) for a in samples]
    derivative = float(active[1] - active[0]) / (4 * D * M)
    linear_width = sqrt(X / (4 * M)) / D
    assert abs(derivative - theoretical / log(2)) <= linear_width
    return {
        "tickets": cut,
        "gate_slope": theoretical,
        "entropy_slope": slope(obs),
        "entropy_width": width,
        "activation_slope": derivative,
        "activation_width": linear_width,
        "TV": float(abs(model[1] - model[0]).sum() / 2),
        "TV_without_program_ticket": D * abs(cut[1] - cut[0]) / T,
        "disclosed_counts": [
            [a[i, :j].sum(axis=0).tolist() for i, j in enumerate(cut)] for a in samples
        ],
    }


def pack(i, j, letter):
    return (1 << 15) | (i << 14) | (j << 2) | letter


def restrict(word, cut):
    if not word:
        return 0
    i, j = (word >> 14) & 1, (word >> 2) & (T - 1)
    return word if j < cut[i] else 0


def run():
    rng = np.random.default_rng(SEED)
    registration = path.checks()
    wire = journal.link()
    balls = design()
    cells, pred, points = calibration(rng)
    angles, logbook = pilot(rng, balls)
    actual = {k: (c, angles[r]) for k, (c, r) in balls.items()}
    for c, r in actual.values():
        assert acos(c[0]) + r <= pi / 2 + 1e-12
    cuts = {k: [tickets(x, c, r) for x in points] for k, (c, r) in actual.items()}
    incl = order(actual)
    assert order(balls) <= incl
    for a, b in incl:
        assert all(i <= j for i, j in zip(cuts[a], cuts[b], strict=True))
    samples = [draw(rng, t) for t in (-D, D)]
    records = {}
    for k, (c, r) in balls.items():
        rec = summarize(cuts[k], samples)
        ideal = 0.5 * (weight(TARGET[0], c, r) - weight(TARGET[1], c, r))
        predicted = sum(w * weight(x, c, r) for x, w in pred)
        rec.update(
            {
                "centre": c.tolist(),
                "aperture": r,
                "measured_aperture": angles[r],
                "ideal_weighted_flux": ideal,
                "ideal_slope": log(2) * ideal,
                "sign_odd_prediction": log(2) * predicted,
            }
        )
        rec["sign_odd_bounds"] = limits(pred, c, r)
        assert (
            rec["sign_odd_bounds"][0] <= rec["ideal_slope"] <= rec["sign_odd_bounds"][1]
        )
        for i, x in enumerate(points):
            t = cuts[k][i]
            for j in (0, t - 1, t, T - 1):
                if 0 <= j < T:
                    assert (first_angle(x, c, j) <= angles[r]) == (j < t)
        records[k] = rec
    groups = {}
    for i, name in enumerate(CELLS):
        ends = sorted({0, T, *(t[i] for t in cuts.values())})
        groups[name] = [
            {
                "lo": j,
                "hi": k,
                "labels": [a[i, j:k].sum(axis=0).tolist() for a in samples],
            }
            for j, k in itertools.pairwise(ends)
        ]
    n = 4 * M
    return {
        "manifest": registration["manifest"],
        "extract": registration["extract"],
        "seed": SEED,
        "offers_per_program": M,
        "calibration_per_bank": N,
        "receiver": wire["receiver"],
        "transfer": D,
        "pilots": logbook,
        "cells": cells,
        "inclusions": sorted([a, b] for a, b in incl),
        "cuts": records,
        "first_disclosures": first_hits(cuts, samples),
        "disclosure_bins": groups,
        "ticket_table_sha256": sha256(
            np.stack(samples).astype("<i8").tobytes()
        ).hexdigest(),
        "costs": {
            "private_ticket_bits": 12 * n,
            "H_checks_including_reset": 32 * n,
            "H_preparation_retries": int(rng.negative_binomial(n, wire["success"])),
            "stock_retries": int(rng.negative_binomial(n, registration["probability"])),
            "encoding_retries": int(rng.negative_binomial(n, 0.5)),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
