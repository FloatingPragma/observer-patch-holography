"""Fixed-point proof on the layout paths connecting the two endpoint reports."""

from hashlib import sha256
import json
from math import pi

import numpy as np
from scipy.sparse import csr_matrix

from . import separation_work as sw
from . import whole_sweep as u

RAW = json.loads(sw.OUT.read_bytes())


def close(s, links):
    out = set(s)
    for i in links:
        out |= {w[:i] + w[i : i + 2][::-1] + w[i + 2 :] for w in out}
    return out


def reach(s, layers):
    steps = [set(s)]
    for links in layers:
        steps.append(close(steps[-1], links))
    return steps


def certify(side, layers, starts):
    # In the independent integer basis coordinate zero is the three-even ray.
    same = ["4010" + w[4:] for w in starts]
    prefix = "40011" if side == "N" else "40110"
    lower = [prefix + w[5:] for w in starts]
    goals = same + lower
    fwd = reach(starts, layers)
    rev = reach(goals, layers[::-1])[::-1]
    path = [x & y for x, y in zip(fwd, rev, strict=True)]
    a = csr_matrix(
        (
            np.full(len(starts), u.Q, dtype=np.int64),
            (np.arange(len(starts)) * 5, np.arange(len(starts))),
        ),
        shape=(5 * len(starts), len(starts)),
    )
    v = a, 0 * a
    pos = list(starts)
    for j, row in enumerate(layers):
        basis = sorted(close(path[j], row))
        assert len(basis) <= 1620 and path[j + 1] <= set(basis)
        slot = {word: k for k, word in enumerate(pos)}
        old = [slot.get(w, len(pos)) for w in basis]
        ids = (5 * np.array(old)[:, None] + np.arange(5)).ravel()
        # Inject into this contact layer and discard layouts outside its cone.
        rows = np.flatnonzero(ids < 5 * len(pos))
        lift = csr_matrix(
            (np.ones(len(rows), np.int64), (rows, ids[rows])),
            shape=(len(ids), 5 * len(pos)),
        )
        v = tuple(lift @ z for z in v)
        w = np.array([list(map(int, x)) for x in basis])
        stride = 6 ** np.arange(11, -1, -1)
        field = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], 1) - 3 * (side == "P")
        assert (field[:, -1] == 0).all()
        for step in u.layer((w, stride, w @ stride, field), row):
            v = u.mul(step, v)
        pos = basis
    assert len(pos) == len(goals)
    idx = [5 * pos.index(w) for w in goals]
    cols = np.arange(len(goals)) % len(starts)
    return sum(np.asarray(z[idx, cols]).ravel() ** 2 for z in v)


def test_lower_bounds():
    assert sha256(sw.t.OUT.read_bytes()).hexdigest() == RAW["open_tail_sha256"]
    assert RAW["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    assert (1 + 1e-8) ** 45 * 45 * (1e-8 + 128 / u.Q) < 6e-6
    for side in "NP":
        item = RAW[side]
        powers = certify(side, RAW["layers"] * 3, item["starts"])
        # Integers before squaring. Allow 6 millionths on the amplitude.
        for v in powers:
            assert int(v) * 10**12 > (520 * u.Q) ** 2
        assert 514**2 > 260000
        rates = np.array(item["split"] + item["split_lower"]) / sw.UNIT
        assert abs(np.sqrt(powers) / u.Q - np.sqrt(rates)).max() < 6.1e-6
        blocked = RAW["layers"] * 3
        blocked[8] = [8, 4]  # Hold only 0–1 on the third A.
        assert all(w[0] != "4" for w in reach(item["starts"], blocked)[-1])
        panel, _ = sw.t.f.panel(side)
        sel, _ = sw.selected(panel, side)
        assert item["starts"] == [
            "00" + "".join(map(str, w)) for w in panel.data[0][sel]
        ]


def test_cost_and_preparation():
    for side, floor in [("N", 0.00009), ("P", 0.0066)]:
        item = RAW[side]
        a, b, x, y = np.array(item["selected"]) / sw.UNIT
        mid = (a + b) / 2
        assert mid - np.linalg.norm([(a - b) / 2, x - mid, y - mid]) > floor + 4e-6
        drift = np.array(item["electric_change"]) / sw.UNIT
        full = drift + pi / 2 * np.array(item["odd"]) / sw.UNIT
        assert min(drift) < 0 < max(drift)
        error = 1e-4 * (1 + pi / 2)
        assert 0.615 + error < min(full) <= max(full) < 0.914 - error
        for start, initial in zip(item["starts"], item["initial_squares"], strict=True):
            prefix = "40011" if side == "N" else "40110"
            for word, delta in [
                (start, 0),
                ("4010" + start[4:], 0),
                (prefix + start[5:], -1 if side == "N" else -3),
            ]:
                assert word[5:7] == "11"
                inc = [0, 1, 1, 1, 0, -3]
                cuts = np.cumsum([inc[int(k)] for k in word]) - 3 * (side == "P")
                assert cuts @ cuts == initial + delta
