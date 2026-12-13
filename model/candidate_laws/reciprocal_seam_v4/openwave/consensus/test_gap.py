"""Sparse full-path check, including the change of exchange matching."""

from collections import defaultdict
from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import gap


def swap(w, j):
    return w[:j] + w[j : j + 2][::-1] + w[j + 2 :]


def price(w):
    f = np.cumsum([gap.Q[x] for x in w])
    assert f[-1] == 0
    return int(f @ f)


@cache
def local(change):
    g = np.pi / 4
    return expm(-1j * np.array([[g, -g], [-g, g + change / 108]]))[:, 0]


def step(v, layer, field):
    out = {w: x * np.exp(-1j * field * price(w) / 108) for w, x in v.items()}
    for j in layer:
        if not any(w[j] != w[j + 1] for w in out):
            continue
        nxt = defaultdict(complex)
        for w, x in out.items():
            t = swap(w, j)
            a, b = local(field * (price(t) - price(w)))
            nxt[w] += a * x
            nxt[t] += b * x
        out = nxt
    return out


def work(v, layer):
    g = np.pi / 4
    return 6 * sum(
        (
            price(w) / 108 * abs(x) ** 2
            + g
            * sum(
                (x.conjugate() * (x - v.get(swap(w, j), 0))).real
                for j in layer
                if w[j] != w[j + 1]
            )
        )
        for w, x in v.items()
    )


def translate(w, d):
    # Controlled transposition of blocks. The other six positions are empty.
    x = gap.START
    z = list(w)
    z[x : x + 6], z[x - d : x - d + 6] = w[x - d : x - d + 6], w[x : x + 6]
    return tuple(z)


def test_full_paths_and_switch():
    layers = gap.binding.apparatus(False)["layers"]
    x = gap.START
    for s, names in [
        (1, "1141151154"),
        (4, "1151151144"),
        (16, "1141141155"),
        (0, "1144151115"),
        (9, "0001235000"),
    ]:
        w = (0,) * x + tuple(map(int, names)) + (0,) * (457 - x - 10)
        assert sum(gap.Q[j] for j in w[x : x + 6]) ** 2 == s
        for d in gap.LENGTHS:
            for field in [1, 0]:
                a, b = {w: 1}, {translate(w, d): 1}
                for n, layer in enumerate(layers[:2], 1):
                    if field:
                        assert abs(work(b, layer) - work(a, layer) - d * s / 18) < 2e-10
                    a, b = step(a, layer, field), step(b, layer, field)
                    assert a.keys() == {translate(t, d) for t in b}
                    odd = (
                        sum(abs(v - b[translate(t, d)]) ** 2 for t, v in a.items()) / 4
                    )
                    assert abs(odd - np.sin(field * n * d * s / 216) ** 2) < 1e-12
                    if field:
                        assert abs(work(b, layer) - work(a, layer) - d * s / 18) < 2e-10


def test_replay():
    r = gap.read()
    check(r, json.loads(Path(gap.__file__).with_suffix(".json").read_bytes()))
    assert r["error_gain"] < 26
    assert r["arms"]["P"]["odd"][1][0] - r["arms"]["N"]["odd"][1][0] > 0.092
