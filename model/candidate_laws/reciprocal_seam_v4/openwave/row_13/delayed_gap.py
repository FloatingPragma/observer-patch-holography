"""Two eligible arrivals on a free guide, with a separate early-read control."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import front_gap as f, free_pair_gap as pair

m = f.open_tail.m
OUT = Path(__file__).with_suffix(".json")
UNIT = pair.UNIT


def schedule(chart, d, gap=3):
    priority = chart["priorities"][-d - 9 :]
    order = sorted(range(len(priority)), key=priority.__getitem__)
    layers = [
        [order[k] for k in layer] for layer in m._layers([(j, j + 1) for j in order])
    ]
    period, arrivals = f.appointments(chart["priorities"], d)
    assert period == len(layers)
    for pre, links in zip(layers[:2], pair.t.f.LAYERS[:2], strict=True):
        assert tuple(k - d for k in pre if k >= d) == links and d - 1 not in pre
    # Trace the terminal prefix back to just after the second comparison.
    stop = arrivals[-1] + period
    width = gap + 1
    for count in reversed(range(2, stop)):
        if width - 1 in layers[count % period]:
            width += 1
    assert width == d + 2
    return layers, arrivals[-1]


def source(side):
    """Two exposed places after AB. Keep both orders coherent within a block."""
    path = pair.N_PHASE if side == "N" else pair.P_PHASE
    data, x = pair.lines(side, json.loads(path.read_bytes()))
    g, _ = pair.t.f.panel(side)
    assert all(np.array_equal(a, b) for a, b in zip(g.data, data, strict=True))
    w = data[0]
    a = x.reshape(-1, 2)
    for links in pair.t.f.LAYERS[:2]:
        a = g.layer(links) @ a
    a = a.reshape(-1, 5, 2)
    blocks = {}
    for other in (0, 1, 4, 5):
        first = (w[:, 0] == 4) & (w[:, 1] == other)
        if not first.any():
            continue
        cols = [a[first]]
        if other != 4:
            second = (w[:, 0] == other) & (w[:, 1] == 4)
            assert np.array_equal(w[first, 2:], w[second, 2:])
            cols.append(a[second])
        blocks[other] = np.array(cols).reshape(len(cols), -1, 2)
    return blocks


def corridor(d, side, other):
    # Keep the initial d vacant places and the two places that can feed them.
    # The right electric boundary may be nonzero. It is constant per block.
    width = d + 2
    w = np.zeros((width * (width - 1), width), int)
    j, k = np.array(list(permutations(range(width), 2))).T
    w[np.arange(len(w)), j] = 4
    w[np.arange(len(w)), k] = other
    w = np.unique(w, axis=0)
    stride = 6 ** np.arange(width - 1, -1, -1, dtype=np.int64)
    codes = w @ stride
    cuts = np.cumsum(np.array(m.Q)[w], axis=1) - 3 * (side == "P")
    data = w, stride, codes, cuts
    gates = [m.gate(k, data, []) for k in range(width - 1)]
    phase = np.exp(-1j * (cuts[:, :-1] ** 2).sum(1) / 108)[:, None, None]
    ids = [4 * 6 + other]
    if other != 4:
        ids.append(other * 6 + 4)
    y = np.zeros((len(w), 1, len(ids)), complex)
    y[codes.searchsorted(ids), 0, range(len(ids))] = 1
    return w, y, phase, gates


def channel(d, side, other, layers, first, gap=3):
    w, y, phase, gates = corridor(d, side, other)
    upper = (w[:, 0] == 4)[:, None, None]
    for n in range(2, first + len(layers)):
        if n == first:
            early = y[upper[:, 0, 0], 0]
            y = np.concatenate([y, y * upper, y * ~upper], axis=2)
        y *= phase
        for k in layers[n % len(layers)]:
            if k < len(gates):
                gates[k](y)
    end = upper[:, 0, 0] & (w[:, 1 : gap + 1] == 0).all(1)
    free, yes, no = np.split(y[end, 0], 3, axis=1)
    np.testing.assert_allclose(free, yes + no, atol=2e-13, rtol=0)
    return dict(first=early, free=free, early_yes=yes, early_no=no)


def readings(d, side, chart, blocks):
    layers, first = schedule(chart, d)
    effects = {}
    for other, source_block in blocks.items():
        maps = channel(d, side, other, layers, first)
        for key, matrix in maps.items():
            h = matrix.conj().T @ matrix
            z = np.einsum("abi,ac,cbj->ij", source_block.conj(), h, source_block)
            effects[key] = effects.get(key, 0) + z
    edge = sum(b[0].conj().T @ b[0] for b in blocks.values())
    np.testing.assert_allclose(effects["first"], edge / 2**d, atol=2e-13, rtol=0)
    return dict(
        receiver=chart["holders"][-d - 10],
        early=first,
        stop=first + len(layers),
        **{name: pair.t.facts(h) for name, h in effects.items()},
    )


def read():
    raw = f.OUT.read_bytes()
    chart = json.loads(raw)
    out = dict(
        manifest=chart["manifest"],
        front_gap_sha256=sha256(raw).hexdigest(),
        free_pair_sha256=sha256(pair.OUT.read_bytes()).hexdigest(),
        gap=3,
        unit=UNIT,
    )
    for side in "NP":
        blocks = source(side)
        out[side] = {str(d): readings(d, side, chart, blocks) for d in (6, 7, 15, 16)}
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
