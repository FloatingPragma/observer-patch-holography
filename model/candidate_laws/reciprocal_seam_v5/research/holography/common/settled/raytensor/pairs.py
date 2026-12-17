"""Decode signed quadratic profiles from unaddressed pilot pairs on the v5 fork."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import ceil, sqrt
from pathlib import Path

import numpy as np

from . import experiment as e
from . import panel as p

HERE = Path(__file__).parent
SEED = 202612171429
IJ = tuple(combinations_with_replacement(range(3), 2))
POLAR = list(product((-1, 1), repeat=2))
X = 29


def latent(f, mixed):
    # Keep all misses. Code values and signed probabilities are certified
    # rational, so large draws have reproducible input across BLAS builds.
    passed, means = p.observe(f, mixed)

    def rational(z):
        return F(round(float(z) * 10240), 10240)

    mass = rational(passed) ** 2
    b = list(map(rational, means))
    v, _, m = p.design()
    nodes = [[F(float(z)) for z in loc] for loc in v]
    w = [a / n for a, n in zip(m, (1, 24, 24, 8), strict=True) for _ in range(n)]
    h = [(sum(a * x for a, x in zip(b, loc, strict=True)) / 3) ** 2 for loc in nodes]
    ref = sum(a * x for a, x in zip(w, h, strict=True))
    table = []
    for weight, avg in zip(w, h, strict=True):
        # Conditional difference count probability and signed difference.
        q = mass - (mass**2 + avg * ref) / 2
        diff = (ref - avg) / 2
        table.append(
            [weight * (q + diff) / 2, weight * (q - diff) / 2, weight * (1 - q) / 2]
        )
    probs = np.array(table, dtype=object)
    assert sum(probs[:, 0] - probs[:, 1]) == 0
    return np.array(nodes, dtype=object), probs


def questions(v, tab, i, j, shuffle):
    def one(x, y):
        second = 1 if shuffle else 1 + y * v[:, j]
        scores = (1 + x * v[:, i]) * second / 4
        a, b, c = scores @ tab
        return [a / 2, b / 2, c / 2, a / 2, b / 2, c / 2, c]

    probs = np.array([one(x, y) for x, y in POLAR], dtype=object)
    assert probs.sum() == 1 and probs.min() >= 0
    assert probs[[0, 1], :].sum(axis=0)[0] == probs[[0, 1], :].sum(axis=0)[1]
    if shuffle:
        assert np.array_equal(probs[:, 0], probs[:, 1])
    return np.asarray(probs, float)


def operators():
    eye = np.array([int(i == j) for i, j in IJ])
    invert = -24 * np.eye(6) - 8 * np.outer(eye, eye)
    z = np.array([0.5, 0.5, 0.0])
    displaced = np.array([z[i] * z[j] * (1 + (i != j)) for i, j in IJ])
    return np.vstack([invert, eye @ invert, (eye - 6 * displaced) @ invert])


def public(hist):
    # Keep only separate histograms per intervention. The coupling of the
    # simulation is private. The rows are signs and the columns D, B, blank.
    totals = hist.sum(axis=1)
    sides = []
    for i in (0, 1):
        d = hist[:, i] + hist[:, 2]
        b = hist[:, i + 3] + hist[:, 5]
        sides.append(np.column_stack([d, b, totals - d - b]))
    return np.stack(sides)


def infer(game, f):
    # Only the public marks, gain and filter norm are used here.
    n = game["offers_per_axis_pair"]
    d = float(f.gain)
    receipt = np.array(game["pilot_pair_and_label"])
    assert receipt.shape == (6, 2, 4, 3) and (receipt.sum(axis=(2, 3)) == n).all()
    diff = receipt[:, 0, :, :2].sum(axis=2) - receipt[:, 1, :, :2].sum(axis=2)
    pair = 18 / (n * d * d) * (diff @ np.prod(POLAR, axis=1))
    single = 18 / (n * d * d) * (diff @ np.array(POLAR)[:, 0])
    amp = operators()
    coeff = np.vstack([amp, np.eye(6)])
    x = float(f.normal[0])
    upper = min(1, d * (x + sqrt(x * x - 1)))
    limit = 18 / (d * d)
    widths = limit * (
        upper * np.sqrt(2 * X * np.sum(coeff**2, axis=1) / n)
        + 4 * X * np.max(abs(coeff), axis=1) / (3 * n)
    )
    return np.column_stack([np.r_[amp @ pair, single], widths])


def sample(rng, f, mixed, shuffle):
    v, tab = latent(f, mixed)
    n = ceil(F(2**34, 1) / f.gain**2)
    obs = []
    for i, j in IJ:
        prob = questions(v, tab, i, j, shuffle)
        obs.append(public(rng.multinomial(n, prob.ravel()).reshape(4, 7)).tolist())
    game = {
        "normal": list(map(str, f.normal)),
        "gain": str(f.gain),
        "offers_per_axis_pair": n,
        "pilot_pair_and_label": obs,
    }
    values = infer(game, f)
    game["matrix_centre_displaced_single"] = values.tolist()
    return game


def run():
    result = {
        "seed": SEED,
        "manifest": p.sky.registration()["manifest"],
        "pilots": p.native(),
    }
    rng = np.random.default_rng(SEED)
    frames = p.settings()
    for name, mixed, rand in [
        ("ray", False, False),
        ("mixture", True, False),
        ("shuffle", False, True),
    ]:
        result[name] = [sample(rng, f, mixed, rand) for f in frames]
    return e.rounded(result)


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    opt = arg.parse_args()
    result = run()
    out = HERE / "pairs.json"
    if opt.write:
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        e.replay(result, json.loads(out.read_text()))
    for name in ("ray", "mixture", "shuffle"):
        print(name, result[name][-1]["matrix_centre_displaced_single"][6:8])


if __name__ == "__main__":
    main()
