"""Ordinary unmarked purchases following the stopped 1940 release."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
menu = run_path(str(HERE / "program.py"))
light = run_path(str(HERE.parents[1] / "light/acquire.py"))
P = light["P"]
X, panel = menu["X"], menu["panel"]
guide = light["GUIDE"]
assert guide[-1] == X and menu["residents"].isdisjoint(guide)


def apparatus(width, tail=None):
    core = panel | menu["residents"]
    for _ in range(12):
        core |= {v for u in core for v in P.chart(u)}
    sites = (
        set(guide) | set(map(int, light["OLD"]["rosters"]))
        if tail is None
        else set(guide[-tail:])
    ) | core
    for _ in range(width - 1):
        sites |= {v for u in sites for v in P.chart(u)}
    mesh = P.native_map(sites)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    return mesh, ids


def acquire(width, programs=None, survey_sites=panel, inquiry=None, tail=None):
    if programs is None:
        programs = menu["menus"]()
    mesh, ids = apparatus(width, tail)
    route = guide if tail is None else guide[-tail:]
    cases = {}

    def pay(base, funds, limit=-1):
        give = {ids[u]: n for u, n in funds.items()}
        bank = P.reserve(base, give)
        P.advance_reserved(bank, give, limit=limit)
        assert (limit == 2 or bank.settled) and not bank.mask.any()
        before = base.credit + base.debit
        logs = {}
        for i in np.flatnonzero(before != bank.credit + bank.debit):
            u = 2 * mesh.names[i // 2] + int(i) % 2
            logs[u] = bank.words(i)[int(before[i]) :].tobytes().hex()
            # A journal ending at an edge of the finite simulation would
            # invalidate the full-sphere reading. Allow real collectors only.
            if bank.debit[i] > base.debit[i]:
                for k, v in enumerate(P.chart(u)):
                    if bank.sent[i, k] > base.sent[i, k]:
                        assert (v in ids and mesh.near[i, k] == ids[v]) or P.drain(
                            v // 2
                        )
        return bank, logs

    survey = dict.fromkeys(sorted(survey_sites), 2)
    for mode, turn, reverse in (
        ("pulse", 1, False),
        ("opposite", -1, True),
        ("empty", 1, False),
        ("local", 1, False),
    ):
        stock = np.zeros_like(mesh.stock)
        hand = np.zeros_like(mesh.hand)
        if tail is None:
            _, loc, _, old = light["bench"]["base"](15, 2, turn)
            for u in map(int, light["OLD"]["rosters"]):
                stock[ids[u]] = 1
                hand[ids[u]] = old[loc(u)]
            for j, u in enumerate(light["bench"]["SHUTTERS"]):
                stock[ids[u]] = int(j % 3 == 2)
        for u, v in zip(route, route[1:]):
            stock[ids[u]] = 1
            hand[ids[u]] = P.chart(u).index(v)
        for u, h in menu["opening"]().items():
            stock[ids[u]] = int(u != X)
            hand[ids[u]] = h
        order = mesh.priority if reverse else np.sort(mesh.near, axis=1)
        order[order == mesh.sink] = -1
        start = P.Settlement(
            replace(
                mesh,
                stock=stock,
                hand=hand,
                priority=order,
                mask=np.zeros_like(mesh.mask),
            )
        ).advance()
        shot = {"empty": {}, "local": {guide[-2]: 1}}.get(
            mode, {(1940 if tail is None else route[0]): 1}
        )
        ready, launch = pay(start, shot)
        assert ready.credit[ids[X]] == int(mode != "empty")
        rows = {}
        for name, funds in programs.items():
            after, issued = pay(ready, funds)
            if inquiry is not None:
                rows[name] = [issued, inquiry(after, pay)]
                continue
            _, fresh = pay(after, survey, limit=2)
            _, probe = pay(after, {X: 1})
            rows[name] = [issued, fresh, probe]
        cases[mode] = dict(launch=launch, rows=rows)
        print("collar", width, mode, len(rows), flush=True)
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All four openings and 44 programs agree at both widths.")
