"""Which charge words can two exterior receivers distinguish after free contacts?"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np

from ..row_04 import rail_tag as rt
from . import face_balance, rail_flux

OUT = Path(__file__).with_suffix(".json")
NAMES = rt.NAMES
PAIRS = ("AB", "DL")
SCALES = (18, 162, 1458)


def channels():
    ids, reg = rt.inputs()
    data = json.loads(rail_flux.OUT.read_text())
    assert data["chart_sha256"] == reg["chart_sha256"]
    g = rail_flux.Chart({i: r for i, *r in data["adjacency"]})
    taps = [tuple(reg["panels"][t]["tap"]) for t in "PQ"]
    for tap in taps:
        list(g.series(tap, 2))
    path = np.zeros((11, 10), dtype=np.int64)
    values = []
    edges = []
    for i, (a, b, *_) in enumerate(reg["edges"]):
        path[b] = path[a]
        path[b, i] = -1
        edges.append(NAMES[a] + NAMES[b])
        e = defaultdict(F)
        face_balance.add(e, (ids[a], ids[b]), 1)
        f = (e, [F()] * len(g.area))
        rows = []
        for m in SCALES:
            f = face_balance.step(g, f)
            r = [m * f[0][tap] for tap in taps]
            assert all(x.denominator == 1 for x in r)
            rows.extend(map(int, r))
        values.append(rows)
    return edges, path, np.array(values, dtype=np.int64)


def number(rows):
    a = np.ascontiguousarray(rows)
    return int(np.unique(a.view(np.dtype((np.void, a.itemsize * a.shape[1])))).size)


def wordset():
    return np.array([-3, 0, 1], dtype=np.int64)[
        np.indices([3] * 11, dtype=np.int8).reshape(11, -1).T
    ]


def features(words):
    edges, path, channels_by_edge = channels()
    passive = path @ channels_by_edge
    flux = words @ path
    a, b = [edges.index(name) for name in PAIRS]
    assert (channels_by_edge[[a, b], 2] == [39, 2]).all()
    jump = np.column_stack(
        [words[:, NAMES.index(y)] - words[:, NAMES.index(x)] for x, y in PAIRS]
    )
    answer = np.column_stack(
        [words.sum(1), words @ passive[:, [2, 5]], jump @ np.array([39, 2])]
    )
    return answer, flux[:, [a, b]], jump, passive


def decode_jump(difference):
    j = round(difference / 39)
    k = (difference - 39 * j) / 2
    if j not in (-4, -3, -1, 0, 1, 3, 4) or k not in (-4, -3, -1, 0, 1, 3, 4):
        raise ValueError("unexpected shift")
    return j, int(k)


def decode(words, keys, total, P2, Q3, active):
    """An unseen jump remains provisionally zero. Report incompatible trials."""
    seen = [set(), set()]
    for reading in active:
        for k, j in enumerate(decode_jump(reading - P2)):
            if j:
                seen[k].add(j)
    if max(map(len, seen)) > 1:
        raise ValueError("inconsistent sharp input")
    a, b = [next(iter(s), 0) for s in seen]
    hits = (keys == [total, P2, Q3, 39 * a + 2 * b]).all(axis=1)
    if hits.sum() != 1:
        raise ValueError("no compatible word")
    return words[hits][0].tolist()


def hop(flux, jump):
    d = jump * (flux + jump / 2) / 108
    g = pi / 4
    w = np.hypot(g, d)
    return (g * np.sin(2 * w) / w) ** 2


def q_alone(words, mask):
    edges, path, coeff = channels()
    pairs = ("AB", "EH", "DL")
    columns = [edges.index(key) for key in pairs]
    weight = coeff[columns, 5]
    assert weight.tolist() == [-188, 3, 31]
    possible = list(product((-4, -3, -1, 0, 1, 3, 4), repeat=3))
    assert len(set(np.array(possible) @ weight)) == len(possible)
    j = np.column_stack(
        [words[:, NAMES.index(b)] - words[:, NAMES.index(a)] for a, b in pairs]
    )
    keys = np.column_stack([words.sum(1), words @ (path @ coeff[:, 5]), j @ weight])
    probs = hop(words[mask] @ path[:, columns], j[mask])
    rates = [min(p[x != 0]) for p, x in zip(probs.T, j[mask].T, strict=True)]
    return dict(
        links=list(pairs),
        weights=weight.tolist(),
        total_keys=number(keys),
        neutral_keys=number(keys[mask]),
        miss_five=sum((1 - x) ** 5 for x in rates),
    )


def report():
    words = wordset()
    keys, flux, jump, passive = features(words)
    p = hop(flux, jump)
    neutral = keys[:, 0] == 0
    result = {}
    for name, mask, n in (
        ("zero", neutral, 5),
        ("known", np.ones(len(words), dtype=bool), 44),
    ):
        table = keys[mask]
        bound = [min(p[mask & (j != 0), i]) for i, j in enumerate(jump.T)]
        assert number(table) == len(table)
        result[name] = dict(
            count=len(table),
            passive=number(table[:, :3]),
            with_AB=number(np.column_stack([table[:, :3], jump[mask, 0]])),
            with_DL=number(np.column_stack([table[:, :3], jump[mask, 1]])),
            resolved=number(table),
            hop_min=bound,
            copies=n,
            miss=sum((1 - x) ** n for x in bound),
        )
    silent = words[neutral & (keys[:, 1] == 0) & (keys[:, 2] == 0)]
    assert not (silent @ passive).any()
    return dict(
        chart=rt.inputs()[1]["chart_sha256"],
        order=NAMES,
        P2=passive[:, 2].tolist(),
        Q3=passive[:, 5].tolist(),
        Q_only=q_alone(words, neutral),
        silent={
            "".join(NAMES[i] for i in np.flatnonzero(w == -3)) or "zero": w.tolist()
            for w in silent
        },
        **result,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
