"""Release the two trine signals onto fixed paths to a single buyer."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import ctypes
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "acquire.py"))
A, D, LAB = T["A"], T["D"], T["LAB"]

# Both Level 202 mounts use the same second cell. Original y has no free exit.
SECOND = dict(
    u=33360920,
    v=33360909,
    x=33360927,
    y=32674322,
    g=33360910,
    eu=33360899,
    cu=32674308,
    r0=33360905,
    k0=33360992,
    e0=32674320,
    r1=33360907,
    k1=33360922,
    e1=33360996,
    c0=32674327,
    c1=33360999,
)


def wiring(whole):
    # Two paths x--y, a bridge between interior nodes, and an empty exit.
    if whole:
        return (
            (
                5,
                1026,
                1049,
                1036,
                19,
                22,
                21,
                114,
                125,
                100,
                103,
                96,
                9,
                528,
                535,
                532,
                539,
                542,
                537,
                514,
                519,
                516,
            ),
            (15, 12, 531, 540, 543, 538, 533, 626, 631, 624, 585, 48),
            (1026, 1031, 1028, 2051, 2054, 2049, 1536, 513, 518, 517, 540),
            1028,
            1053,
        )
    return (
        (
            32676865,
            32674304,
            33360897,
            33360902,
            33360901,
            33363970,
            33363975,
            33363972,
            33358339,
            33358342,
            33358341,
            32670722,
        ),
        (
            33360927,
            33360924,
            33360915,
            33360918,
            33360917,
            33361010,
            33361021,
            33361022,
            33361017,
            33360994,
            33360949,
            33360950,
            33360945,
            32674376,
            32674417,
            32674422,
            32674419,
            32674324,
            32674331,
            32674334,
            32674333,
            32674322,
        ),
        (32674304, 32674311, 32674306, 32674329, 32674334),
        32674306,
        32676869,
    )


def layout(width, sense):
    a, ids, cells, _ = T["layout"](width, sense)
    if width != 4:
        cells[1] = SECOND.copy()
    p, q, bridge, root, end = wiring(width == 4)
    parent = {root: end}
    for chain, join in ((p, bridge[0]), (q, bridge[-1]), (bridge, root)):
        j = chain.index(join)
        assert 0 < j < len(chain) - 1
        for path in (chain[: j + 1], chain[: j - 1 : -1]):
            for u, v in pairwise(path):
                assert u not in parent
                parent[u] = v
    private = {c[key] for c in cells for key in D["template"]()}
    sites = private | set(parent) | {end}
    assert len(sites) == 26 + len(parent) + 1
    assert not sites.intersection((-1, A["physical"](a, 0), A["physical"](a, a.bea)))
    assert [(c["x"], c["y"]) for c in cells] == [(p[0], p[-1]), (q[0], q[-1])]
    chart = {
        str(u): [
            [A["physical"](a, int(i)) for i in side[ids[u]]]
            for side in (a.near, a.priority)
        ]
        for u in sites
    }
    stock, hand, mask = map(np.zeros_like, (a.stock, a.hand, a.mask))
    for c in cells:
        for k, (target, m, n) in D["template"]().items():
            u = c[k]
            hand[ids[u]] = chart[str(u)][0].index(c[target])
            stock[ids[u]] = n
            mask[ids[u]] = m
    for u, v in parent.items():
        hand[ids[u]] = chart[str(u)][0].index(v)
        stock[ids[u]] = int(u != root)
    opening = replace(
        a, stock=stock, hand=hand, mask=mask, sources=np.flatnonzero(mask).tolist()
    )
    return opening, ids, cells, chart, parent, root


def prepare(quiet, ids, cells, axis, sign, ticket, flip):
    plans = [D["schedule"](cfg, flip) for cfg in D["source"](axis, sign, ticket)]
    b = LAB["DRV"]["fork"](quiet)
    app = LAB["Lab"](b, ids)
    for c in cells:
        for k in D["SUPPLY"]:
            app.funds(c[k], 1)
    for phase in range(2):
        for c, plan in zip(cells, plans, strict=True):
            app.command([ids[c[key]] for key in plan[phase]])
    for c in cells:
        for key in D["RETIRE"]:
            app.park(c[key])
    assert b.credit.sum() == b.debit.sum() == 22
    assert b.stock[-1] == 16 and b.stock[:-1].max() == 1
    assert not b.page.any()
    return b


def release(b, ids, cells, choices, sense):
    shot = LAB["DRV"]["fork"](b)
    app = LAB["Lab"](shot, ids)
    for c, side in zip(cells, choices, strict=True):
        app.funds(c["uv"[side]], 2)
    shot.progress[1] = 0
    assert (
        app.engine.advance(
            ctypes.byref(app.view),
            b.a.sink,
            b.a.bea,
            shot.front.shape[1],
            sense < 0,
            -1,
        )
        == 0
    )
    assert shot.settled and shot.stock[-1] == 16
    assert shot.debit.sum() == shot.credit.sum()
    return shot


def run(width, sense):
    a, ids, cells, chart, parent, root = layout(width, sense)
    quiet = A["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    records = {}
    sites = {u: ids[int(u)] for u in chart}
    for name, axis, sign, ticket, flip in D["programs"]():
        b = prepare(quiet, ids, cells, axis, sign, ticket, flip)
        assert not b.credit[ids[root]]
        for label, choices in zip(D["AXES"], D["CHOICES"], strict=True):
            shot = release(b, ids, cells, choices, sense)
            assert shot.credit[ids[root]] == 2 and shot.debit[ids[root]] == 1
            assert not set(np.flatnonzero(shot.credit + shot.debit)).difference(
                sites.values()
            )
            records[name + label] = {
                u: shot.words(i).tobytes().hex() for u, i in sites.items()
            }
    print(width, sense, root, len(records), flush=True)
    return dict(
        mount=[width, sense],
        cells=cells,
        chart=chart,
        parent=parent,
        root=root,
        records=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = [run(*m) for m in A["MOUNTS"]]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "shared.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
