"""Minimum mean excitation above the lowest line for every lift of the same sweep."""

from hashlib import sha256
from itertools import combinations
import json
from math import sqrt, tau
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from . import guide, pair, planck

ROOT = Path(__file__).parent.parent
SEED = 20261213202
EPS = pair.ERROR / 2
ETA = 1e-10
PAD = 1e-11
PAIRS = list(combinations(range(3), 2))


def setup(panel):
    a = 5 if panel["charge_A"] == -3 else 4
    order = 1 if panel["birth_first"] else -1
    sector = Sector(
        ((0, 1), (0, 2))[::order],
        {0: a, 1: 9 - a, 2: 0},
        (panel["write_AH"], panel["gate_reference"])[::order],
    )
    # A, H, B. Exchange U with the vacancy while leaving the lower in place.
    mirror = sector.words.index(tuple({0: 4, 4: 0, 5: 5}[v] for v in sector.initial))
    assert len(sector.words) == 6 and len(sector.layers) == 2
    return sector, mirror


def collect(panel, rng):
    s, i = setup(panel)
    banks = []
    for n in (1, 2, 3):
        y = s.evolve(2 * n)
        rates = [abs(y[0] + z * y[i]) ** 2 / 2 for z in (1, -1)]
        banks.append(pair.sample(rng, [*rates, 1 - sum(rates)]))
    p = abs(s.evolve(18)[0]) ** 2
    return banks, pair.sample(rng, [p, 1 - p])


def recover(angles, probabilities):
    """Conditional weights in a sector of exchange parity, with propagated errors."""
    d = np.array([angles[j] - angles[i] for i, j in PAIRS])
    a = 2 * (1 - np.cos(np.outer([1, 2, 3], d)))
    inv = np.linalg.inv(a)
    rhs = 1 - 2 * np.array(probabilities)
    x = inv @ rhs
    # For q=(w0 w1,w0 w2,w1 w2), sum |q| <= 1/3. Bound x-q by
    # inv times data and phase errors plus the inverse residual times q.
    r = np.max(abs(inv @ a - np.eye(3)), axis=1)
    error = (
        abs(inv) @ np.array([2 * EPS + (4 * n * ETA + PAD) / 3 for n in (1, 2, 3)])
        + r / 3
        + PAD
    )
    lo, hi = x - error, x + error
    if min(lo) <= 0:
        raise ValueError("Unresolved pair of lines")
    weights = []
    for j in range(3):
        il = [k for k, e in enumerate(PAIRS) if j in e]
        other = 3 - sum(il)
        u, v = il
        weights.append(
            [
                sqrt(lo[u] * lo[v] / hi[other]) - PAD,
                sqrt(hi[u] * hi[v] / lo[other]) + PAD,
            ]
        )
    if sum(x[0] for x in weights) > 1 or sum(x[1] for x in weights) < 1:
        raise ValueError("Inconsistent parity weights")
    return weights


def energies(phases, weights):
    """Try every possible lowest line. Increasing a lift by a whole turn only adds."""
    all_edges = []
    for i, base in enumerate(phases):
        distances = [(x - base) % tau for x in phases]
        if any(min(x, tau - x) <= 2 * ETA for j, x in enumerate(distances) if i != j):
            raise ValueError("Unresolved phase order")
        low = sum(
            a * max(0, d - 2 * ETA)
            for (a, _), d in zip(weights, distances, strict=True)
        )
        high = sum(
            b * (d + 2 * ETA) for (_, b), d in zip(weights, distances, strict=True)
        )
        all_edges.append([low - PAD, high + PAD])
    return all_edges


def forecast(phases, weights, n, shift):
    """Return to the original three reported labels after n sweeps."""
    w = np.array(weights)
    phase = np.array(phases) + np.repeat([0.0, shift], 3)
    amplitude = w.mean(axis=1) @ np.exp(-1j * n * phase)
    error = sum(w[:, 1] - w[:, 0]) / 2 + n * ETA + PAD
    return [
        float(max(0, abs(amplitude) - error) ** 2),
        float(min(1, abs(amplitude) + error) ** 2),
    ]


def location_floor(upper):
    """A single upper bound on return to any subspace containing the launch."""
    if not 0 <= upper <= 1:
        raise ValueError("Bad return bound")
    return max(0.0, 4 * (1 - sqrt(upper)) / 3 - PAD)


def decode(receipt, banks, held):
    phases = receipt["even_phase"] + receipt["odd_phase"]
    w = []
    for i in (0, 1):
        p = [pair.mean(bank, tuple(int(k == i) for k in range(3))) for bank in banks]
        w.extend([[a / 2, b / 2] for a, b in recover(phases[i * 3 : i * 3 + 3], p)])
    costs = energies(phases, w)
    lower = min(x[0] for x in costs)
    upper = min(x[1] for x in costs)
    # Allow either orientation and an independent price origin in each block.
    split_min = 0.0
    for i in (0, 3):
        split_min += min(
            a
            for sign in (1, -1)
            for a, _ in energies([sign * z for z in phases[i : i + 3]], w[i : i + 3])
        )
    # One upper bound on the probability of finding the lower back at home.
    home = pair.mean(banks[0], (1, 1, 0))
    original = forecast(phases, w, 9, 0)
    rival = forecast(phases, w, 9, 0.02)
    p = pair.mean(held, (1, 0))
    return dict(
        banks=banks,
        lower_home=home,
        location_only=location_floor(min(1.0, home + 2 * EPS)),
        independent_blocks=split_min,
        weights=w,
        per_ground=costs,
        minimum=[lower, upper],
        nominal_lower_eV=int(planck.ev(lower, 2) / 1e20) * 10**20,
        sharp_9=held,
        expected=original,
        odd_shift=rival,
        matches=bool(original[0] - EPS <= p <= original[1] + EPS),
        shifted_matches=bool(rival[0] - EPS <= p <= rival[1] + EPS),
    )


def read(mounted=False):
    paths = [ROOT / "slice202/long_13952.json", ROOT / "rest_reference/beat.json"]
    raw = [x.read_bytes() for x in paths]
    source, receipt = map(json.loads, raw)
    digest = source["manifest_sha256"]
    assert (
        sha256(raw[0]).hexdigest() == receipt["source_sha256"]
        and receipt["manifest_sha256"] == digest
    )
    assert (
        sha256(
            (ROOT / "slice202/receipts/level202-r13952/manifest.json").read_bytes()
        ).hexdigest()
        == digest
    )
    if mounted:
        assert (
            sha256((guide.MOUNT / "manifest.json").read_bytes()).hexdigest() == digest
        )
    rng = np.random.default_rng(SEED)
    results = {}
    for key, t in sorted(source["panels"].items()):
        b, held = collect(t, rng)
        results[key] = decode(receipt["panels"][key], b, held)
    return dict(
        release=receipt["release"],
        manifest_sha256=digest,
        input_sha256=[sha256(o).hexdigest() for o in raw],
        sampling_seed=SEED,
        trials=pair.TRIALS,
        radius=EPS,
        line_radius=ETA,
        matched_counts_per_sweep=2,
        panels=results,
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
