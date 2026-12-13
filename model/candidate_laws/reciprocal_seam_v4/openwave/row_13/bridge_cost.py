"""Predict the first rejoining cost and charge transfer from two early cuts."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import escape as e
from . import fragment_meter as f
from .reader import measure
from .joint_rates import replay

CHARGES = (0, 1, -3)
PAIRS = list(product(CHARGES, repeat=2))
UNIT = 10**13


def move(q):
    w = np.hypot(np.pi / 4, q**2 / 216)
    return (np.pi / 4 * np.sin(w) / w) ** 2


def predict(a, b):
    """Charge a at 4 just before its visit, b at 7 just before its visit."""
    p, q = move(a), move(b)
    odd = transfer = 0.0
    for left, right in product((0, 1), repeat=2):
        weight = (p if left else 1 - p) * (q if right else 1 - q)
        diff = b * right - a * left
        if left != right or diff:
            odd += weight / 2
        elif left and a == 1:  # both alternating triples send one colour
            odd += weight / 3
        if diff:
            transfer += weight * move(diff)
    return float(odd), float(transfer)


def record(x):
    k = x.reshape(-1, 6)
    return np.rint(UNIT * measure((k.conj().T @ k)[None])[0]).astype(int).tolist()


def experiment(m, chart, control=False):
    data, spaces, ids = e.m.sector(12)
    words, _, _, cuts = data
    _, price, _, split = e.setup(data, spaces, ids)
    swaps, d = e.projection()
    if control:
        # Same words. Rotate within the singlet space to a colour-odd bridge
        # at preparation. Internal colour motion remains active.
        d = (np.eye(5) - swaps[2]) @ d
        d /= np.linalg.norm(d)
    v = np.zeros((len(price), 5, 6), complex)
    v[split] = d[None, :, None] * m[:, None, :]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]

    def advance(x, layer):
        x *= phase
        for k in chart["layers"][layer]:
            gates[k](x)

    # On one bank write only a at count 20 and b at count 22.
    early = []
    for a in CHARGES:
        t = v.copy()
        t[cuts[:, 3] != -a] = 0
        advance(t, 0)
        advance(t, 1)
        for b in CHARGES:
            early.append(record(t[cuts[:, 7] == b]))

    # On a fresh bank do neither. At 23 ask the actual exchange sign.
    for layer in range(3):
        advance(v, layer)
    assert not np.any(v[cuts[:, 5] != 0])
    # Exchange S_5 with its write, via lexical codes and colour ranks.
    _, stride, codes, _ = data
    diff = words[:, 6].astype(int) - words[:, 5]
    ix = codes.searchsorted(codes + diff * int(stride[5] - stride[6]))
    np.testing.assert_array_equal(ix[ix], np.arange(len(ix)))
    exchanged = v[ix]
    colour = (words[:, 5] == 1) & (words[:, 6] == 1)
    # On the supported part exactly three colours lie in each half.
    exchanged[colour] = swaps[2] @ v[colour]
    odd = record((v - exchanged) / 2)

    # On another copy let that comparison act. Read the middle field only.
    advance(v, 3)
    return dict(early=early, odd=odd, transfer=record(v[cuts[:, 5] != 0]))


def read(mounted=False):
    raw = Path(e.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    chart = e.m.route(12, mounted)
    assert chart["layers"] == list(map(list, f.LAYERS))
    assert all(data[k] == v for k, v in chart.items())
    assert data["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    row = next(t for t in data["release"] if t["count"] == 20)
    m = e.decode(row["fragment_block"])
    return dict(
        **chart,
        manifest=data["manifest"],
        escape_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        counts=[20, 22, 23, 24],
        pairs=list(map(list, PAIRS)),
        predictions=[list(predict(*ab)) for ab in PAIRS],
        success=record(m),
        split=experiment(m, chart),
        rotated=experiment(m, chart, True),
    )


verify = replay("success", "split", "rotated")


if __name__ == "__main__":
    e.cli(read, __file__, verify=verify)
