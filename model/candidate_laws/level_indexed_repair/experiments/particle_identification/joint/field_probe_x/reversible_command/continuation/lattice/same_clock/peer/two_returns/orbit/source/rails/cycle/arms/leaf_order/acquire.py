"""New eight-register openings on the reference law. No grants after release."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import sys

import numpy as np

LAW = next(p for p in Path(__file__).resolve().parents if (p / "service.c").exists())
sys.path.insert(0, str(LAW))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def placement(level, reverse):
    a = prepare(level, stock=1, reverse_priority=reverse)
    doors = a.near.tolist()

    def leaves(worker, parent):
        j = doors[worker].index(parent)
        return [doors[worker][(j + k) % 3] for k in (1, 2)]

    p = 0
    h = doors[p][0]
    c, d = leaves(h, p)
    ids = [p, h, c, d, *leaves(c, h), *leaves(d, h)]
    assert len(set(ids)) == 8 and a.sink not in ids
    assert sum(v in ids for u in ids for v in doors[u]) == 14
    active = np.zeros_like(a.active)
    active[ids] = True
    near = np.full_like(a.near, a.sink)
    priority = np.full_like(a.priority, -1)
    for u in ids:
        near[u] = [v if v in ids else a.sink for v in doors[u]]
        peers = [v for v in a.priority[u] if v in ids]
        priority[u, : len(peers)] = peers
    opening = replace(
        a,
        bea=h,
        near=near,
        priority=priority,
        active=active,
        stock=active.astype(np.int32),
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    return opening, ids


def release(a, ids, setting, x, y, funding):
    p, h, c, d, left, _, first, second = ids
    targets = [h, p, left, first if setting == "pair" else second, c, c, d, d]
    hand = a.hand.copy()
    for i, j in zip(ids, targets, strict=True):
        hand[i] = a.near[i].tolist().index(j)
    stock = a.stock.copy()
    stock[ids] += [1, funding, 5, 6, 4 - 4 * x, 4 * x, 5 - 2 * y, 3 + 2 * y]
    opening = replace(a, stock=stock, hand=hand)

    def books(backwards):
        b = Settlement(opening).advance(reverse=backwards)
        assert b.settled and (b.stock[ids] == 1).all()
        assert b.stock[a.sink] == funding + 24
        return dict(
            words=[b.words(u).tobytes().hex() for u in ids],
            front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate((p, h))],
            first=b.first.tolist(),
            direct=b.direct.tolist(),
        )

    row = books(False)
    assert row == books(True)
    return dict(
        setting=setting,
        x=x,
        y=y,
        funding=funding,
        stock=stock[ids].tolist(),
        hand=hand[ids].tolist(),
        **row,
    )


def acquire():
    result = []
    for level, reverse in product((2, 202), (False, True)):
        a, ids = placement(level, reverse)
        trials = product(("single", "pair"), (0, 1), (0, 1), (7, 6))
        result.append(
            dict(
                level=level,
                reversed_priority=reverse,
                ids=ids,
                names=[a.address(i) for i in ids],
                sink=a.sink,
                near=a.near[ids].tolist(),
                priority=a.priority[ids].tolist(),
                trials=[release(a, ids, *t) for t in trials],
            )
        )
    return result
