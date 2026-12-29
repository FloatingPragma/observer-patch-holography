"""Replay bounded Level 202 signed releases with the complete-Level-4 price assay."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROFILE = runpy.run_path(str(HERE / "profile.py"))
SMALL = runpy.run_path(str(HERE.parent / "small_charge/acquire.py"))


def exposure(mesh, guide, setting, rows, q):
    sphere, counts = SMALL["sphere"], SMALL["counts"]
    slots = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    ids = {i: i for i in range(mesh.sink)}

    def compact(words):
        return {str(slots[int(address)]): book for address, book in words.items()}

    def panel(bank, sites):
        prices = SMALL["price"](bank, ids, sorted(sites))
        for price in prices.values():
            price["words"] = compact(price["words"])
        return prices

    tip = guide[-1]
    terminal = rows[tip]
    assert {q[v] for v in terminal} == {-1, 0, 1}
    finish = next(v for v in terminal if q[v] == setting)
    residents = set(guide) | set(terminal)
    stock = np.zeros_like(mesh.stock)
    stock[sorted(residents)] = 1
    hand = np.zeros_like(mesh.hand)
    for u, v in zip(guide, (*guide[1:], finish), strict=True):
        hand[u] = rows[u].index(v)
    for u in set(terminal) - set(guide):
        hand[u] = next(
            i for i, v in enumerate(rows[u]) if v in rows and v not in residents
        )
    cold = sphere.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert cold.settled and not counts(cold).any()
    base = panel(cold, residents | {v for u in residents for v in rows[u] if v in rows})
    start = guide[0]
    bank = sphere.reserve(cold, [start])
    sphere.advance_reserved(bank, [start], limit=0)
    panels = {"0": panel(bank, [start])}
    frames = []
    while not bank.settled:
        before = counts(bank)
        bank.advance(limit=1)
        frame = compact(SMALL["delta"](bank, before))
        if frame:
            frames.append(frame)
            sites = (
                residents
                if len(frames) in (len(guide) - 1, len(guide))
                else map(int, frame)
            )
            panels[str(len(frames))] = panel(bank, sites)
            assert len(frames) < 200
    return dict(
        grants=[start],
        residents=sorted(residents),
        base=base,
        frames=frames,
        panels=panels,
    )


def run():
    names, rows, q, _ = PROFILE["study"]()
    runs = []
    for reverse in (False, True):
        mesh = SMALL["prepare"](202, stock=1, reverse_priority=reverse)
        assert mesh.names == names
        assert set(rows) == {u for u in range(mesh.sink) if mesh.active[u]}
        for u, doors in rows.items():
            assert mesh.near[u].tolist() == doors
        group = {}
        for path in PROFILE["GUIDES"]:
            for setting in (-1, 0, 1):
                group[f"{q[path[0]]}/{setting}"] = exposure(
                    mesh, path, setting, rows, q
                )
        runs.append(group)
    return {"runs": runs}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both signed releases, with three terminal settings and two receiver priorities, reproduced."
    )
