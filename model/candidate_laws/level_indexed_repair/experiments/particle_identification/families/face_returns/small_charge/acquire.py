"""Release and assay signed work tracks on the complete 5,120-home Level 4 sphere."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
PROFILE = runpy.run_path(str(HERE / "profile.py"))
PAIR = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))
sphere, price, counts, delta = (
    PAIR[k] for k in ("sphere", "prices", "counts", "delta")
)
from opening import prepare  # noqa: E402


def exposure(mesh, guide, q, setting):
    tip = guide[-1]
    neighbours = [int(v) for v in mesh.near[tip]]
    assert len(set(neighbours)) == 3 and mesh.sink not in neighbours
    finish = next(v for v in neighbours if q[v // 2] == setting)
    residents = set(guide) | set(neighbours)
    sites = sorted(residents)
    stock = np.zeros_like(mesh.stock)
    stock[sites] = 1
    hand = np.zeros_like(mesh.hand)
    for u, v in zip(guide, guide[1:] + [finish], strict=True):
        hand[u] = mesh.near[u].tolist().index(v)
    for u in set(neighbours) - set(guide):
        # This working branch can itself spend into a previously empty catcher.
        v = next(v for v in mesh.near[u] if v != mesh.sink and v not in residents)
        hand[u] = mesh.near[u].tolist().index(v)
    cold = sphere.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert cold.settled and not counts(cold).any()
    ids = {u: u for u in range(mesh.sink)}
    catchers = {int(v) for u in sites for v in mesh.near[u] if v != mesh.sink}
    base = price(cold, ids, sorted(residents | catchers))
    start = guide[0]
    bank = sphere.reserve(cold, [start])
    sphere.advance_reserved(bank, [start], limit=0)
    panels = {"0": price(bank, ids, [start])}
    frames = []
    while not bank.settled:
        old = counts(bank)
        bank.advance(limit=1)
        if not (frame := delta(bank, old)):
            continue
        frames.append(frame)
        panel = (
            sites
            if len(frames) in (len(guide) - 1, len(guide))
            else sorted(map(int, frame))
        )
        panels[str(len(frames))] = price(bank, ids, panel)
        assert len(frames) < 200
    return dict(
        grants=[start], residents=sites, base=base, frames=frames, panels=panels
    )


def check_chart(level, mesh, graph, drains):
    assert mesh.names == list(range(20 * 4**level))
    assert {j for j in mesh.names if not mesh.active[2 * j]} == drains
    for h, vs in graph.items():
        for lane in (0, 1):
            physical = [2 * v + 1 - lane if v not in drains else mesh.sink for v in vs]
            assert mesh.near[2 * h + lane].tolist() == physical


def run():
    for level in range(4):
        check_chart(level, prepare(level, stock=1), *PROFILE["geometry"](level))
    graph, drains = PROFILE["geometry"](4)
    (q,) = PROFILE["kernel"](graph)
    guides = [PROFILE["longest"](graph, q, sign) for sign in (-1, 0, 1)]
    runs = []
    for pri in (False, True):
        mesh = prepare(4, stock=1, reverse_priority=pri)
        check_chart(4, mesh, graph, drains)
        rows = {
            f"{q[g[0] // 2]}/{setting}": exposure(mesh, g, q, setting)
            for g in guides
            for setting in (-1, 0, 1)
        }
        runs.append(rows)
    return dict(level=4, placement=1, drains=sorted(drains), guides=guides, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "18 single-grant releases on the complete 5,120-home sphere and their quiet twins."
    )
