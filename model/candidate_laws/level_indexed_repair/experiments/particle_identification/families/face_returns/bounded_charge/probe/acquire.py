"""Pulse the terminal of both register tracks and price two independent catchers."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
PROFILE, SMALL = LAB["PROFILE"], LAB["SMALL"]
GUIDES = PROFILE["GUIDES"]
TIP = (3214, 3215)
NEAR = (3037, 3036)
DRIVER = (3397, 3396)
FAR = (3582, 3583)
SOURCES = {"blank": (), "+": (2536,), "-": (2537,)}
DRIVES = {"off": (), "both": DRIVER, "odd": DRIVER[:1], "even": DRIVER[1:]}


def run(reverse):
    names, rows, q, _ = PROFILE["study"]()
    mesh = SMALL["prepare"](202, stock=1, reverse_priority=reverse)
    assert mesh.names == names
    sphere, counts = SMALL["sphere"], SMALL["counts"]
    compact = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(names) for lane in (0, 1)
    }
    ids = {i: i for i in range(mesh.sink)}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    for path, tip, near, donor, far in zip(GUIDES, TIP, NEAR, DRIVER, FAR, strict=True):
        assert tip == path[-1] and rows[tip] == [path[-2], near, donor]
        assert rows[donor][:2] == [tip, far] and q[donor] == 0
        for u, v in zip(path, (*path[1:], near), strict=True):
            stock[u] = 1
            hand[u] = mesh.near[u].tolist().index(v)
        stock[donor] = 1
        hand[donor] = mesh.near[donor].tolist().index(tip)
    assert all(stock[u] == stock[u ^ 1] and hand[u] == hand[u ^ 1] for u in rows)
    cold = sphere.Settlement(
        replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert cold.settled and not counts(cold).any()

    def words(tickets):
        return {str(compact[int(k)]): text for k, text in tickets.items()}

    def panel(bank, sites):
        measured = SMALL["price"](bank, ids, sites)
        for value in measured.values():
            value["words"] = words(value["words"])
        return measured

    def release(bank, grants, science=False):
        clone = sphere.reserve(bank, list(grants))
        sphere.advance_reserved(clone, list(grants), limit=0)
        frames, arrival = [], {}
        while not clone.settled:
            before = counts(clone)
            clone.advance(limit=1)
            if frame := words(SMALL["delta"](clone, before)):
                frames.append(frame)
                if science and len(frames) == 4:
                    arrival = panel(clone, TIP)
        return clone, frames, arrival

    groups = {}
    for name, switches in DRIVES.items():
        driven, drive_words, _ = release(cold, switches)
        before = panel(driven, (*TIP, *NEAR, *FAR))
        sources = {}
        for label, grants in SOURCES.items():
            end, trace, arrival = release(driven, grants, True)
            sources[label] = dict(
                science=trace, arrival=arrival, catchers=panel(end, (*NEAR, *FAR))
            )
        groups[name] = dict(drive=drive_words, before=before, sources=sources)
    return groups


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        [run(False), run(True)], separators=(",", ":"), sort_keys=True
    ).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Both receiver priorities reproduced all 24 source, drive and matched-blank readings."
    )
