"""Disjoint observer apertures and a joint colour/charge pointer on one trial ray."""

from fractions import Fraction
from hashlib import sha256
from math import floor, ceil
from pathlib import Path

import numpy as np

from .spectral import require

PAIRS = ((0, 2), (1, 4), (3, 5))


def association(word, lowers):
    colour = [j for j, v in enumerate(word) if v == 1]
    assignments = [set() for _ in PAIRS]
    for j, v in enumerate(word):
        if v != 5:
            continue
        d = [min(abs(j - colour[a]), abs(j - colour[b])) for a, b in PAIRS]
        if d.count(min(d)) != 1:
            return False
        assignments[d.index(min(d))].add(j)
    thirds = sorted(2 - 3 * len(group) for group in assignments)
    return thirds == ([-1, -1, 2] if lowers == 2 else [-1, 2, 2])


def charge_and_colour(words, ray, projected, metric, projector_denominator, lowers):
    counts = [0, 0, 0, 0]
    for word, z, p in zip(words, ray, projected, strict=True):
        incident = projector_denominator**2 * sum(int(g) * int(x) ** 2 for g, x in zip(metric, z))
        passed = sum(int(g) * int(x) ** 2 for g, x in zip(metric, p))
        require(0 <= passed <= incident, "Pass outside incident probability")
        bank = 0 if association(word, lowers) else 2
        counts[bank] += passed
        counts[bank + 1] += incident - passed
    total = sum(counts)
    ratios = [Fraction(n, total) for n in counts]
    conditional = Fraction(counts[0], counts[0] + counts[1])

    def bounds(v):
        return [floor(v * 10**6), ceil(v * 10**6)]

    seed = int.from_bytes(
        sha256(f"twelve owners | nearest distinct pair | {lowers} lower".encode()).digest()[:8], "big"
    )
    size = 2**20
    shots = np.random.default_rng(seed).multinomial(size, np.array(ratios, dtype=float))
    require(
        np.max(np.abs(shots / size - np.array(ratios, dtype=float))) < 0.002,
        "Independent pointer bank differs",
    )
    return {
        "protocol_sha256": sha256(Path(__file__).with_name("JOINT.md").read_bytes()).hexdigest(),
        "outcomes": ["charge and three odd", "charge only", "three odd only", "neither"],
        "incident_probability_millionths": [bounds(v) for v in ratios],
        "given_charge_three_odd_millionths": bounds(conditional),
        "simulated_shots": size,
        "simulated_counts": shots.tolist(),
        "seed": seed,
    }
