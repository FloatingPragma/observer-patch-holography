"""Separate three tagged groups while retaining the complete first return fringe."""

import json
from pathlib import Path

from flint import arb, acb, ctx
import numpy as np
from scipy.linalg import expm

from . import free_pair_gap as pair, three_returns as old

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
# Each row lists places by occupied rank. Four alternatives on rank seven
# are four separate columns, not a single superposition.
PICKS = {
    "N": [
        [36, 58, 79],
        [100, 126, 138],
        [165, 166],
        [218, 231, 244],
        [290],
        [308],
        [350, 362, 374, 386],
        [406],
        [423],
    ],
    "P": [
        [32, 47, 75],
        [100, 126, 138],
        [165],
        [208, 238, 271],
        [290],
        [308, 309, 310],
        [350, 362, 374, 386],
        [406],
        [423],
    ],
}


def original(side, slots):
    """Full complex return matrices. The only possible extra outward transfer
    at B of sweep two cannot re-enter before the final comparison."""
    source = pair.N_PHASE if side == "N" else pair.P_PHASE
    data, lines = pair.lines(side, json.loads(source.read_bytes()))
    guide, _ = pair.t.f.panel(side)
    words = data[0]
    w = np.unique(
        np.concatenate([np.insert(words, j, 0, axis=1) for j in range(11)]), axis=0
    )
    stride = 6 ** np.arange(10, -1, -1, dtype=np.int64)
    codes = w @ stride
    cut = -3 * int(side == "P")
    field = np.cumsum(np.array(pair.t.m.Q)[w], axis=1) + cut
    ids = codes.searchsorted(words @ stride[1:])
    assert not w[ids, 0].any() and np.array_equal(w[ids, 1:], words)
    v = np.zeros((len(w), 5, 2), complex)
    v[ids] = lines
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in guide.signs]
    gates = [pair.t.m.gate(k, (w, stride, codes, field), turns) for k in range(10)]
    phase = np.exp(-1j * ((field**2).sum(1) - cut**2) / 108)[:, None, None]
    assert tuple(slots[-11:-9]) == (2, 3)
    out = []
    for j in range(14):
        v *= phase
        for i in np.flatnonzero(slots[-10:] == j % 7 + 1):
            gates[i](v)
        if j == 8:
            for label in [1, 4, 5]:
                q = pair.t.m.Q[label]
                delta = ((cut + q) ** 2 - cut**2) / 108
                h = np.diag([0, delta]) + np.pi / 4 * np.array([[1, -1], [-1, 1]])
                v[w[:, 0] == label] *= expm(-1j * h)[0, 0]
        if j % 7 == 6:
            out.append(lines.reshape(-1, 2).conj().T @ v[ids].reshape(-1, 2))
    return out


def diagonal(slots, jump, start, lag):
    """Interval return amplitude for one isolated rank with potential −jump*x/108."""
    g = arb.pi() / 4
    d = arb(int(jump)) / 216
    w = (g * g + d * d).sqrt()
    s = w.sin() / w
    v = {start: acb(1)}
    for t in range(7 * lag):
        out = {}
        for x, z in v.items():
            left = x and slots[x - 1] == t % 7 + 1
            right = x < len(slots) and slots[x] == t % 7 + 1
            if left or right:
                step = -1 if left else 1
                a = z * acb(0, (2 * x + step) * d - g).exp()
                out[x] = out.get(x, 0) + a * acb(w.cos(), -step * d * s)
                out[x + step] = out.get(x + step, 0) + a * acb(0, g * s)
            else:
                out[x] = out.get(x, 0) + z * acb(0, 2 * x * d).exp()
        v = out
    return v[start], set(v)


def triangle(slots, jump, sites, lag):
    rows = [diagonal(slots, jump, x, lag) for x in sites]
    assert all(
        live.intersection(sites) == {x}
        for x, (_, live) in zip(sites, rows, strict=True)
    )
    z = [r[0] for r in rows]
    areas = [(z[i - 2].conjugate() * z[i - 1]).imag for i in range(3)]
    weights = [a / sum(areas) for a in areas]
    assert all(q > arb("0.25") for q in weights)
    assert abs(sum(q * b for q, b in zip(weights, z, strict=True))) < arb("1e-25")
    return weights


def span(slots, sites):
    edges = np.array([[min(s), max(s)] for s in sites])
    extent = []
    for duration in [-7, 28]:
        left, right = edges.T.copy()
        for t in range(abs(duration)):
            step = t % 7 + 1 if duration > 0 else 7 - t % 7
            assert left[0] > 0 and right[-1] < len(slots)
            left -= slots[left - 1] == step
            right += slots[right] == step
        extent.append((left, right))
    lo = np.minimum(extent[0][0], extent[1][0])
    hi = np.maximum(extent[0][1], extent[1][1])
    assert np.all(lo[1:] - hi[:-1] >= 2)
    return lo, hi


def certify(side, slots):
    sites = PICKS[side]
    charges = np.array([1, 1, 0, 1, 1, -3 * int(side == "N"), 1, -3, 1])
    fields = np.cumsum(np.r_[-3 * int(side == "P"), charges])
    assert fields[-1] == 0
    jump = np.diff(fields**2)
    lo, hi = span(slots, sites)
    squares = -jump[:, None] * np.stack((lo, hi), axis=1)
    with ctx.workprec(128):
        weights = [
            triangle(slots, jump[i], sites[i], lag)
            for i, lag in [(0, 3), (1, 2), (3, 1)]
        ]
        # At lag four all other returns are contractions.
        bound = arb(1)
        for i in [4, 7, 8]:
            bound *= abs(diagonal(slots, jump[i], sites[i][0], 4)[0])
        assert bound < arb(".005")
    return {
        "sites": sites,
        "jump": jump.tolist(),
        "rank_1_2_4_weights": [[round(float(q) * UNIT) for q in w] for w in weights],
        "fourth_product_upper_millionths": int(float(bound) * 10**6) + 1,
        "guards": [int(lo[0]), int(455 - hi[-1])],
        "gaps": [int(lo[i] - hi[i - 1] - 1) for i in (3, 6)],
        "electric_numerators": [int(squares.min(1).sum()), int(squares.max(1).sum())],
    }


def read():
    data, slots = old.chart()
    prior = json.loads(OUT.with_name("free_return.json").read_bytes())
    result = dict(manifest=data["manifest"], inputs=prior["inputs"], unit=UNIT)
    for side in "NP":
        row = certify(side, slots)
        row["input_real_imag"] = [
            np.rint(UNIT * np.stack((z.real, z.imag), axis=-1))
            .astype(np.int64)
            .tolist()
            for z in original(side, slots)
        ]
        result[side] = row
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
