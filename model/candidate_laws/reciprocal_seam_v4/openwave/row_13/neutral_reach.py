"""Compare one exported upper at two ranges on the full registered path."""

from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ...dynamics import _layers
from . import front_gap as f, free_pair_gap as pair

OUT = Path(__file__).with_suffix(".json")
BORDERS = ((19, 176), (271, 428))
UNIT = pair.t.UNIT


def chart():
    old = json.loads(f.OUT.read_bytes())
    route, priority = f.route(old["manifest"])
    assert route == old["holders"] and priority == old["priorities"]
    holders = route[1:]
    edges = list(pairwise(holders))
    order = sorted(range(len(edges)), key=priority[1:].__getitem__)
    layers = _layers([edges[k] for k in order])
    slots = np.zeros(len(edges), int)
    for count, layer in enumerate(layers, 1):
        slots[[order[j] for j in layer]] = count
    assert tuple(slots[-11:]) == (2, 3, 4, 2, 1, 4, 3, 2, 1, 2, 3)
    assert max(slots) == 7
    return holders, slots


def reach(left, right, slots):
    # Bound all possible terminal words, including those of negligible amplitude.
    lo, hi, body = left + 1, right, 446
    rows = {}
    wall = False
    for n in range(1, 1001):
        count = (n - 1) % max(slots) + 1
        if lo and slots[lo - 1] == count:
            lo -= 1
        if slots[hi] == count:
            hi += 1
        if slots[body - 1] == count:
            body -= 1
        if body - hi < 2:
            return rows
        rows["last_gap"] = [n, lo, hi, body]
        if not lo:
            wall = True
        if not wall:
            rows["before_outer_end"] = [n, lo, hi, body]
    raise AssertionError("unexpected horizon")


def signs(left, right, slots, horizon):
    # Integer real/imaginary parts with the common denominator
    # sqrt(width) * 2**(count-1) on entry to this matching.
    z = [(int(left < k <= right), 0) for k in range(len(slots) + 1)]
    for j in range(horizon):
        out = [(2 * x, 2 * y) for x, y in z]
        score = 0
        for k in np.flatnonzero(slots == j % 7 + 1):
            x, y = z[k]
            u, v = z[k + 1]
            score += (x - u) ** 2 + (y - v) ** 2
            out[k] = (x + u + y - v, y + v - x + u)
            out[k + 1] = (x + u - y + v, y + v + x - u)
        assert sum(x * x + y * y for x, y in out) == (right - left) * 4 ** (j + 1)
        z = out
        yield Fraction(score, 4**j)


def packets(holders, slots):
    rows = []
    for left, right in BORDERS:
        for k in (left, right):
            assert slots[k] == 3 and max(slots[k - 1], slots[k + 1]) < 3
        assert left > 1 and right + 1 < 445
        limits = reach(left, right, slots)
        pulse = list(signs(left, right, slots, limits["last_gap"][0]))
        rows.append(
            dict(
                first_35=[str(a) for a in pulse[:35]],
                maximum=str(max(pulse)),
                support=[holders[left + 1], holders[right]],
                after=[holders[left], holders[right + 1]],
                gap=[holders[right + 2], holders[444]],
                vacant=444 - right - 1,
                reach=limits,
                internal_A=int(sum(slots[left + 1 : right] == 1)),
            )
        )
    return rows


def extract(words, x):
    """Lower the uniform neutral order by one U on each charge layout."""
    m = int(sum(words[0] == 4))
    i, j = np.where(words == 4)
    reduced = words[i].copy()
    reduced[np.arange(len(i)), j] = 0
    w, inverse = np.unique(reduced, axis=0, return_inverse=True)
    out = np.zeros((len(w), 5, 2), complex)
    np.add.at(out, inverse.ravel(), x[i] / np.sqrt(2 * m))
    np.testing.assert_allclose(pair.t.gram(out), np.eye(2), rtol=0, atol=1e-11)
    return w, out


def core(side, words, x, signs, slots):
    """One fresh vacancy plus the ten original sites suffice through G."""
    w = np.unique(
        np.concatenate([np.insert(words, j, 0, axis=1) for j in range(11)]), axis=0
    )
    stride = 6 ** np.arange(10, -1, -1, dtype=np.int64)
    codes = w @ stride
    cut = -3 * int(side == "P")
    cuts = np.cumsum(np.array(pair.t.m.Q)[w], axis=1) + cut
    assert not cuts[:, -1].any()
    # Subtract the incoming square from the fresh edge only.
    price = ((cuts**2).sum(1) - cut**2) / 108
    assert min(price) >= -1 and max(price) < 4
    src = codes.searchsorted(words @ stride[1:])
    assert np.array_equal(w[src, 1:], words) and not w[src, 0].any()
    v = np.zeros((len(w), 5, 2), complex)
    v[src] = x
    tr = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in signs]
    rows = []
    # E, F and G have only electric waits here. Read their common price once.
    for count in range(1, 6):
        links = np.flatnonzero(slots[-10:] == count)
        row = dict(
            electric=pair.t.facts(
                v.reshape(-1, 2).conj().T @ (price[:, None, None] * v).reshape(-1, 2)
            ),
            odd={},
        )
        for k in links:
            j = codes.searchsorted(
                codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
            )
            swapped = v[j]
            both = (w[:, k] == 1) & (w[:, k + 1] == 1)
            rank = (w[:, :k] == 1).sum(1)
            for r, s in enumerate(signs):
                same = both & (rank == r)
                swapped[same] = s @ v[same]
            row["odd"][str(int(k + 445))] = pair.t.facts(pair.t.gram((v - swapped) / 2))
        rows.append(row)
        v *= np.exp(-1j * price)[:, None, None]
        for k in links:
            pair.t.m.gate(k, (w, stride, codes, cuts), tr)(v)
        np.testing.assert_allclose(pair.t.gram(v), np.eye(2), rtol=0, atol=2e-11)
    return rows


def read():
    holders, slots = chart()
    files = [f.OUT, pair.N_PHASE, pair.P_PHASE]
    result = dict(
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        manifest=json.loads(f.OUT.read_bytes())["manifest"],
        unit=UNIT,
        borders=list(map(list, BORDERS)),
        packets=packets(holders, slots),
    )
    for side, path in zip("NP", files[1:], strict=True):
        chart_data = json.loads(path.read_bytes())
        assert chart_data["manifest"] == result["manifest"]
        data, x = pair.lines(side, chart_data)
        g, _ = pair.t.f.panel(side)
        assert all(np.array_equal(a, b) for a, b in zip(g.data, data, strict=True))
        words = data[0]
        result[side] = dict(
            free=core(side, words, x, g.signs, slots),
            export=core(side, *extract(words, x), g.signs, slots),
        )
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
