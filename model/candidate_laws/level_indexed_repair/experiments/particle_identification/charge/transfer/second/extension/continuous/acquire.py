"""Three single admissions, the same last payment and a held price panel at each receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parents[1] / "run.py"))
physical = base["physical"]
Y, OUT = 32674307, 32676868
ARMS = (
    (
        32674326,
        32674323,
        32674326,
        32674325,
        32674326,
        32674321,
        32674416,
        32674423,
        32674418,
        32674325,
        32674330,
        32674335,
        32674332,
        32674309,
        32674310,
        Y,
    ),
    (
        33358336,
        33358343,
        33358338,
        33363973,
        33363974,
        33363969,
        33358336,
        32670721,
        32676864,
        32670721,
        33358336,
        33363969,
        33360896,
        32674305,
        32674310,
        Y,
    ),
    (
        33360900,
        33360903,
        33360900,
        33360925,
        33360914,
        33363981,
        33360914,
        33360925,
        33360900,
        33363971,
        33360900,
        33360903,
        33360896,
        32674305,
        32674310,
        Y,
    ),
)


def apparatus(width, reverse, vacancy):
    guide = {Y: OUT}
    for arm in ARMS:
        initial = {}
        for u, v in zip(arm, arm[1:]):
            initial.setdefault(u, v)
        for u, v in initial.items():
            assert guide.setdefault(u, v) == v
    panel = {Y}
    for _ in range(4):
        panel |= {
            v for u in panel for v in physical.chart(u) if not physical.drain(v // 2)
        }
    panel.update(guide)
    cover = panel.copy()
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    mesh = physical.native_map(cover)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    for u, v in guide.items():
        stock[ids[u]] = int(u != vacancy)
        hand[ids[u]] = physical.chart(u).index(v)
        assert mesh.near[ids[u], hand[ids[u]]] == ids[v]
    order = np.sort(mesh.near, axis=1)
    if reverse:
        order[order == mesh.sink] = -1
        order = np.sort(order, axis=1)[:, ::-1].copy()
    order[order == mesh.sink] = -1
    cold = physical.Settlement(
        replace(
            mesh, stock=stock, hand=hand, priority=order, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    return cold, ids, sorted(panel)


def run(width):
    rosters = [{}, {}]
    cases = {}
    for priority, roster in enumerate(rosters):
        for name, vacancy in (("open", None), ("catch", Y), ("gap", 32674310)):
            args = apparatus(width, priority, vacancy)
            for site in [None, *(a[0] for a in ARMS)]:
                grants = [] if site is None else [site]
                cases[f"{priority}/{name}/{site}"] = base["record"](
                    *args, roster, grants
                )
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    records = run(4)
    assert records == run(7)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("24 exposures match at both widths with bilateral prices at every cut.")
