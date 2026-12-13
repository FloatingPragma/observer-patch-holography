"""One stock inventory. Read action differences from joint upper reports on moving apertures."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from cmath import phase
from itertools import combinations
from math import asin, atan, cos, sqrt

import numpy as np
from scipy.integrate import quad

from . import branch
from ..slice202 import guide
from ...runner import check

START, WIDTH = 640, 63
HOME = (8, 29, 50)
AWAY = tuple(j + 2 for j in HOME)
WORDS = list(combinations(range(WIDTH), 3))
PHASES = branch.PHASES
SPLITS = ((1, 2), (1, 1, 1))


def momentum(n, v):
    return asin(n * v / sqrt(4 - v * v))


def lagrangian(n, v):
    p = momentum(n, v)
    return v * p - 2 * (atan(1 / n) - asin(cos(p) / sqrt(n * n + 1)))


def difference(fn, split, v):
    return fn(3, v) - sum(fn(n, v) for n in split)


def prepare(m):
    # Select the low branch from the requested receiver speed 2/m.
    t = {n: (1 + m + sqrt(m * m - 1 - n * n)) / 2 for n in (1, 2, 3)}

    def mode(w):
        return branch.inertia.study.amplitude(w, t[len(w)])

    out = np.zeros((len(WORDS), 3), complex)
    for j, w in enumerate(WORDS):
        out[j, 0] = mode(w)
        if w[0] < 21 <= w[1]:
            first = mode(w[:1])
            out[j, 1] = first * mode(w[1:])
            if w[1] < 42 <= w[2]:
                out[j, 2] = first * mode(w[1:2]) * mode(w[2:])
    return out / np.linalg.norm(out, axis=0)


def detector(v, end, j, m, split):
    raw = v[:, j, None] + v[:, 0, None] * PHASES
    weights = np.sum(abs(raw) ** 2, axis=0)
    outputs = []
    for bank, word in ((v, HOME), (v, AWAY), (end, AWAY)):
        triple, other = bank[WORDS.index(word), [0, j]]
        outputs.append(abs(other + PHASES * triple) ** 2 / weights)
    # Three settings suffice with an unknown diagonal. Hold -i back as a check.
    a, b, c, d = (np.array(outputs) * weights).T
    cross = (a - b + 1j * (a + b - 2 * c)) / 4
    assert np.max(abs(d - (a + b - c))) < 1e-15
    fixed, moving = cross[2] / cross[1], cross[2] / cross[0]
    assert max(abs(abs(z) - 1) for z in [fixed, moving]) < 1e-12
    velocity = 2 / m
    gap = phase(moving) / m
    assert abs(gap - difference(lagrangian, split, velocity)) < 1e-12
    assert (
        abs(phase(cross[1] / cross[0]) / 2 - difference(momentum, split, velocity))
        < 1e-12
    )
    return dict(
        split=list(split),
        weights=weights.tolist(),
        probabilities=np.array(outputs).tolist(),
        cross_terms=[[float(z.real), float(z.imag)] for z in cross],
        fixed_phase=phase(fixed),
        moving_phase=phase(moving),
        momentum_difference=phase(cross[1] / cross[0]) / 2,
        action_per_sweep=gap,
    )


def alternating(v, m):
    # The shifted joint reply has its entire predecessor cone in the window.
    states = np.asarray(WORDS)
    lookup = np.zeros((WIDTH,) * 3, int)
    lookup[tuple(states.T)] = np.arange(len(WORDS))
    turns = []
    for parity in (0, 1):
        for rank in range(3):
            q = states[:, rank]
            free = q + 1 < (states[:, rank + 1] if rank < 2 else WIDTH)
            left = np.flatnonzero(free & (q % 2 == parity))
            changed = states[left].copy()
            changed[:, rank] += 1
            turns.append((left, lookup[tuple(changed.T)]))
    final = v.copy()
    for _ in range(m):
        for left, right in turns:
            d = (0.5 + 0.5j) * (final[left] - final[right])
            final[left] -= d
            final[right] += d
    return final


def read():
    chart = json.loads((guide.HERE / "guide.json").read_bytes())
    manifest = (guide.HERE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == chart["manifest_sha256"] == guide.PIN
    s = guide.schedule(chart["source_offsets"], chart["priorities"])
    assert (
        s == chart["schedule"]
        and s["sweep_counts"] == 7
        and s["first_parity"] == START % 2
    )
    runs = []
    for m in (4, 5):
        v = prepare(m)
        final = alternating(v, m)
        records = []
        for j, split in enumerate(SPLITS, 1):
            record = detector(v, final, j, m, split)
            if runs:
                area, err = quad(
                    lambda s: difference(momentum, split, s), 2 / m, 0.5, epsabs=1e-13
                )
                assert err < 1e-12
                prediction = runs[0]["records"][j - 1]["action_per_sweep"] - area
                assert abs(prediction - record["action_per_sweep"]) < 1e-12
                record.update(
                    integrated_momentum_difference=area, from_first_speed=prediction
                )
            records.append(record)
        runs.append(
            dict(
                sweeps=m,
                speed=2 / m,
                local_counts=m * s["sweep_counts"],
                records=records,
            )
        )
    return dict(
        release=json.loads(manifest)["release"],
        manifest_sha256=chart["manifest_sha256"],
        sites=chart["source_offsets"][START : START + WIDTH],
        first_aligned_index=START,
        positions=[list(HOME), list(AWAY)],
        preparation="split + phase times triple, normalized",
        phases=["1", "-1", "i", "-i"],
        stops=["home at launch", "shifted at launch", "shifted after m sweeps"],
        runs=runs,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Both speeds and both fragment comparisons verified")
