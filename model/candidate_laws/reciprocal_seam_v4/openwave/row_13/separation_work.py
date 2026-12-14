"""Two readings of the same live matching, with a resolved neutral separation."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import open_tail as t

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def selected(g, side):
    w = g.data[0]
    tag = np.logical_or.reduce(t.groups(w, 4 if side == "N" else 5))
    mask = tag & (w[:, -1] == 1) & (w[:, :5] == [1, 4, 1, 1, 1]).all(axis=1)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    _, vectors = np.linalg.eigh(even)
    ray = vectors[:, -1]
    np.testing.assert_allclose(even, np.outer(ray, ray), rtol=0, atol=1e-12)
    return np.flatnonzero(mask), ray


def experiment(g, side, layers):
    """Compare every input layout with two distinct separated outputs."""
    ids, ray = selected(g, side)
    data, source = t.extension(g, side)
    w, stride, codes, cuts = data
    start = source[ids]
    end = codes.searchsorted(codes[start] + 4 * (stride[0] - stride[3]))
    assert np.array_equal(cuts[start], cuts[end])
    np.testing.assert_allclose(g.signs[2] @ ray, ray, rtol=0, atol=1e-12)
    tr = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in g.signs]
    gates = [t.m.gate(k, data, tr) for k in range(11)]
    v = np.zeros((len(w), 5, len(ids)), complex)
    v[start, :, np.arange(len(ids))] = ray
    price = (cuts**2).sum(1)
    wait = np.exp(-1j * price / 108)[:, None, None]
    for j in range(12):
        v *= wait
        for k in layers[j % 4]:
            gates[k](v)
    moved = 2 if side == "N" else 4
    loss = codes.searchsorted(codes[end] + stride[3] - stride[moved])
    assert np.all(price[loss] - price[start] == (-1 if side == "N" else -3))
    hit = abs(v[end, :, np.arange(len(ids))] @ ray) ** 2
    lower = abs(v[loss, :, np.arange(len(ids))] @ ray) ** 2
    load = (abs(v) ** 2).sum(axis=1)
    assert abs(load.sum(axis=0) - 1).max() < 1e-11
    # Full D generator at the terminal stop, including every output.
    # Odd sign measured separately using the full exchange including writes.
    ix = codes.searchsorted(codes + (w[:, 6] - w[:, 5]) * (stride[5] - stride[6]))
    swapped = v[ix]
    same = (w[:, 5] == 1) & (w[:, 6] == 1)
    rank = (w[:, :5] == 1).sum(axis=1)
    for k, s in enumerate(g.signs):
        mask = same & (rank == k)
        swapped[mask] = s @ v[mask]
    odd = (abs(v - swapped) ** 2).sum(axis=(0, 1)) / 4
    drift = ((price @ load) - price[start]) / 108
    return ids, ray, hit, lower, odd, drift, price[start]


def pack(values):
    return np.rint(UNIT * np.asarray(values)).astype(np.int64).tolist()


def read():
    raw = t.OUT.read_bytes()
    src = json.loads(raw)
    chart = t.m.route(12, False)
    assert chart["layers"] == src["layers"] and chart["holders"] == src["holders"]
    assert t.f.cuts.s.wiring(False)["manifest"] == src["manifest"]
    chart.update(
        open_tail_sha256=sha256(raw).hexdigest(),
        manifest=src["manifest"],
        companion=src["companion"],
        unit=UNIT,
    )
    for side in "NP":
        g, _ = t.f.panel(side)
        ids, ray, hit, lower, odd, drift, amount = experiment(g, side, chart["layers"])
        x = t.f.low_launch(side, g).reshape(-1, 5, 2)
        arms = ray @ x[ids]
        chart[side] = dict(
            starts=["00" + "".join(map(str, row)) for row in g.data[0][ids]],
            initial_squares=amount.tolist(),
            split=pack(hit),
            split_lower=pack(lower),
            odd=pack(odd),
            electric_change=pack(drift),
            selected=t.facts(arms.conj().T @ arms),
            joint_lower=t.facts(arms.conj().T @ (lower[:, None] * arms)),
            joint=t.facts(arms.conj().T @ (hit[:, None] * arms)),
        )
    return chart


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
