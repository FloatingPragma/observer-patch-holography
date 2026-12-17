"""Predict a held profile, colour comparison and sweep price from one ternary visit."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..row_13.colour_guard import WORDS
from . import line_clocks as lc

u = lc.u
LAYERS = u.split_cost.LAYERS
OUT = Path(__file__).with_suffix(".json")
N, SEED = 2**24, 202612171610
ORDER = (1, -3, 0)
HELD = ("P", "tags", "centre", "rim", "price")
BOUNDS = np.array([[0, 1], [0, 1], [-1, 1 / 3], [-2, 2 / 3], [0, 25]])


def apparatus():
    reg = u.chart()
    u.profile.register(dict(reg, active=list(map(list, LAYERS))))
    assert u.radii(reg["holders"]).tolist() == [4, 3, 2, 1, 0, 1, 2, 3, 4]
    ref = json.loads((lc.HERE / "profile.json").read_bytes())
    assert reg["manifest"] == ref["manifest"]
    g = u.profile.source.guide(False)
    v = np.column_stack([lc.lines(g, label, ref)[0] for label in ("N", "P")])
    frame = u.embedding(g)
    q = np.repeat(np.array(u.profile.v5.Q)[g.data[0]], 5, axis=0)
    return reg, g, v, frame, q


def row(x, y=None):
    """Four populations and the two real then imaginary upper coherences."""
    h = x.conj().T @ (x if y is None else y)
    np.testing.assert_allclose(h[:2, 2:], 0, rtol=0, atol=1e-12)
    return np.r_[
        np.diag(h).real, 2 * h[[0, 2], [1, 3]].real, 2 * h[[0, 2], [1, 3]].imag
    ]


def records(g, x, q):
    block = [q[:, 5] == j for j in ORDER]
    first = [x * b[:, None] for b in block]
    ab = g.layer(LAYERS[1]) @ (g.layer(LAYERS[0]) @ np.hstack(first))
    return np.array([row(y[b]) for y in np.hsplit(ab, 3) for b in block])


def held(g, x, frame, q):
    gates = [g.layer(layer) for layer in LAYERS]
    for _ in range(5):
        for gate in gates:
            x = gate @ x
    accepted = ((g.data[0][:, :9] == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
    pairs = (WORDS[:, ::2] == WORDS[:, 1::2]).all(1)
    tag = np.einsum("rc,lct->lrt", frame[pairs], x.reshape(-1, 5, 4)[accepted])
    out = [row(x[q[:, 9] == -3]), row(tag.reshape(-1, 4))]
    for charge in (q[:, 4], q[:, 0] + q[:, 8]):
        out.append(row(x, charge[:, None] * x / 3))
    price = np.zeros(8)
    for layer, gate in zip(LAYERS, gates, strict=True):
        price += row(x, g.generator(layer) @ x)
        x = gate @ x
    return np.vstack([*out, price])


def controls(matrix):
    local = matrix.reshape(3, 3, 8).sum(1)[:, :4]
    _, _, vh = np.linalg.svd(local)
    # Opposite normalized halves of the null direction. Fix sign by first excited N.
    delta = vh[-1] * np.sign(vh[-1, 1])
    arms = []
    for sign in (1, -1):
        w = np.maximum(sign * delta, 0)
        arms.append(np.r_[w / w.sum(), np.zeros(4)])
    # Equal sector weights, each with a coherent pair in quadrature.
    arms.append(np.r_[np.full(4, 0.25), 0, 0, 0.25, -0.25])
    return np.array(arms)


def allowance(w, distance):
    r = np.ptp(w, axis=1)
    width = BOUNDS[:, 1] - BOUNDS[:, 0]
    sampling = np.hypot(r, width) * sqrt(log(2 * 15 / 1e-6) / (2 * N))
    return sampling + (r + width) * distance + 1e-7


def report():
    reg, g, v, frame, q = apparatus()
    matrix = records(g, v, q)
    target = held(g, v, frame, q)
    inv = np.linalg.pinv(matrix)
    w = target @ inv
    mix = controls(matrix)
    train, check = [
        np.random.default_rng(s) for s in np.random.SeedSequence(SEED).spawn(2)
    ]
    counts = np.array([train.multinomial(N, p / p.sum()) for p in mix @ matrix.T])
    pred = counts @ w.T / N
    lo, hi = BOUNDS.T
    raw = check.binomial(N, ((mix @ target.T - lo) / (hi - lo)).clip(0, 1))
    observed = lo + (hi - lo) * raw / N
    assert np.all(abs(pred - observed) < allowance(w, 0))
    # A prior unread charge record leaves the two questions unchanged.
    pinched = sum(held(g, v * (q[:, 5] == k)[:, None], frame, q) for k in ORDER)
    return {
        "manifest": reg["manifest"],
        "holders": reg["holders"],
        "detector": reg["holders"][5],
        "charge_order": ORDER,
        "held": HELD,
        "seed": SEED,
        "attempts": N,
        "training_counts": counts.tolist(),
        "held_counts": raw.tolist(),
        "unit": u.UNIT,
        "matrix": u.record(matrix),
        "weights": u.record(w),
        "unmasked_inputs": u.record(mix),
        "forecast": u.record(pred),
        "observed": u.record(observed),
        "allowance_at_distance_0.001": u.record(allowance(w, 0.001)),
        "pinched_minus_free": u.record((pinched - target)[:, :4].T),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
