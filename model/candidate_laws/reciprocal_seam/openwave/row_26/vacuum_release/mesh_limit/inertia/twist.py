"""Recover both local factors of the retarded coefficient from flux-phase scans."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from math import exp, pi

import numpy as np

from ......electric import CHARGE_THIRDS, swap_term
from .....receipts import matches
from ...boundary import KAPPA, images
from ...retarded.release import mesh
from ...retarded.source import source
from .measure import HERE, OPENINGS, SCALE

ANGLES = np.arange(4) * pi / 3
RED, BLUE, UPPER, LOWER = 1, 2, 4, 5


def curvature(readings):
    """Negative second derivative for the even native harmonics 0,1,3,4."""
    a, b, c, d = readings
    return (43 * a - 48 * b - 16 * c + 21 * d) / 6


def swap(word, i):
    term = swap_term(word[i], word[i + 1])
    other = word[:i] + (term.left, term.right) + word[i + 2 :]
    return other, term.flux


def members(partner, high, f):
    """Three source preparations with sign draws on the four occupied sites."""
    if partner == "middle":
        for weight, signs in source.bank([1, -0.25 if high else 0, 1]):
            yield weight / 24, source.words(signs)
        return
    target = LOWER if partner == "red_lower" else BLUE
    mean = (0.5 if high else 1) * (1 if target == LOWER else f)
    for word in permutations((1, 2, 3, 5)):
        for i in range(3):
            other, _ = swap(word, i)
            h = mean if set(word[i : i + 2]) == {RED, target} else 0
            for sign in (-1, 1):
                yield (1 + sign * h) / (24 * 3 * 4), {word: 1, other: sign}


def opening(partner, high, k1):
    """Mean of nine odd readings after a twist on one randomly chosen owner."""
    f = exp(-16 * k1 / (4 * KAPPA))
    terms = np.zeros(4)
    weight_sum = 0
    for weight, amplitudes in members(partner, high, f):
        weight_sum += weight * sum(abs(x) ** 2 for x in amplitudes.values())
        for word, amplitude in amplitudes.items():
            for i in range(3):
                other, dq = swap(word, i)
                if other not in amplitudes:
                    continue
                overlap = exp(-dq * dq * k1 / (4 * KAPPA))
                for owner in range(4):
                    shift = CHARGE_THIRDS[word[owner]] - CHARGE_THIRDS[other[owner]]
                    terms += (
                        weight
                        * amplitude
                        * amplitudes[other]
                        * overlap
                        * np.cos(shift * ANGLES)
                        / 4
                    )
    assert abs(weight_sum - 1) < 1e-13
    # Every exterior swap exchanges a colour or lower with an upper.
    # Those words are orthogonal to the opening in all four phase settings.
    return np.rint(SCALE * (9 - terms) / 2).astype(int)


def probe(stock, u, k2):
    """Uniform port after one coherent choice of three full matchings."""
    contrast = swap_term(UPPER, stock).flux
    field = exp(-(contrast**2) * k2 / (4 * KAPPA))
    u = np.array(u) / np.linalg.norm(u)
    probs = np.zeros(4)
    for owner in range(6):
        phases = np.ones((6, 4), complex)
        phases[owner] = np.exp(1j * contrast * ANGLES)
        z = u[:, None] * phases
        for i in range(6):
            # Two parents of the rim site and just one for its outward neighbour.
            a, b = z[i - 1], z[(i + 1) % 6]
            probs += (
                abs(a) ** 2
                + abs(b) ** 2
                + abs(z[i]) ** 2
                + 2 * field * (a.conj() * b).real
            ) / (6 * 9)
    return np.rint(probs * SCALE).astype(int)


def source_read(low, high):
    return 2 * curvature(high - low) / SCALE


def probe_read(probs):
    return (27 / 2) * curvature(probs) / SCALE


def response(x, y):
    return x * y * pi * mesh.K**2 / (128 * mesh.C)


def calculate():
    costs = images(576)[0]
    sources = {}
    probes = {}
    for key in ("middle", "red_lower", "red_blue"):
        low, high = [opening(key, flag, costs[0]) for flag in (False, True)]
        sources[key] = dict(
            low=low.tolist(),
            high=high.tolist(),
            gap=(int(high[0]) - int(low[0])) / SCALE,
            susceptibility=round(float(source_read(low, high)), 10),
        )
    for name, stock in (("lower", LOWER), ("colour", RED), ("vacancy", 0)):
        for label, u in OPENINGS.items():
            bins = probe(stock, u, costs[3])
            y = probe_read(bins)
            probes[name + "_" + label] = dict(
                uniform=bins.tolist(),
                susceptibility=round(float(y), 10),
                coefficient={
                    k: round(response(a["susceptibility"], y), 15)
                    for k, a in sources.items()
                },
            )
    # The released-probe receipt is only opened after the two independent scans.
    raw = (HERE.parents[1] / "retarded/probes/readings.json").read_bytes()
    held = json.loads(raw)["cases"]
    check = {}
    for key, case in held.items():
        label = "colour" if key == "rotated" else key
        value = (
            probes[label + "_ring"]["coefficient"]["middle"] / sources["middle"]["gap"]
        )
        rows = []
        for sample in case["rows"]:
            a, b = sample["pos"]
            radius2 = a * a + b * b + a * b
            rows.append(
                dict(
                    pos=[a, b],
                    prediction=round(value / radius2, 16),
                    compared=round(sample["inward"], 16),
                    ratio=round(sample["inward"] * radius2 / value, 8),
                )
            )
        check[key] = rows
    return dict(
        counter=SCALE,
        sources=sources,
        probes=probes,
        held_sha256=sha256(raw).hexdigest(),
        comparison_per_work=check,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Assertions required")
    if p.parse_args().verify:
        assert matches(HERE / "twists.json", calculate())
        print("Four finite phase settings and held retarded probes verified.")
    else:
        print(json.dumps(calculate(), indent=2, allow_nan=False))
