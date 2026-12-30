"""Test a finite independent motor on the input side of the passive comparator."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "comparator/acquire.py"))
d = parent["design"]
physics = parent["physics"]
S, C, M, G = 1940, 160, 1936, 1943


def cases(guard=True):
    for key, path, spurs, mask in d["experiments"]():
        if key.startswith("g") and key not in ("g0", "g1", "g3", "g7", "g15"):
            continue
        for stops in range(4 if guard else 5):
            for late in (False, True):
                for reverse in (False, True):
                    yield key, path, spurs, mask, stops, late, reverse, 2
    for ticks in (0, 1, 3):
        for late in (False, True):
            for reverse in (False, True):
                yield (
                    "g0",
                    d["base"][2, 1],
                    d["SCIENCE_TURNS"],
                    0,
                    0,
                    late,
                    reverse,
                    ticks,
                )


def label(key, stops, late, reverse, ticks):
    return f"{key}/{stops}/{int(late)}/{int(reverse)}/{ticks}"


def acquire(width, guard=True, aligned=True):
    ref, spurs, closer = d["find"]()
    assert spurs[0] == (G, M)
    if guard:
        spurs = (spurs[0], (1622, 1617), (1619, 1996), (1605, 1986))
    nodes = set.union(set(ref), set(closer), *map(set, d["base"].values()))
    nodes.update(v for _, v in (*spurs, *d["SCIENCE_TURNS"]))
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    baseline = np.sort(mesh.near, axis=1)
    baseline[baseline == mesh.sink] = -1
    baseline = np.sort(baseline, axis=1)
    out = {}
    for key, path, sides, smask, stops, late, rev, ticks in cases(guard):
        hand = np.zeros_like(mesh.hand)
        stock = np.zeros_like(mesh.stock)
        for arm in (path, ref, closer):
            for u, v in zip(arm[1:-1], arm[2:]):
                assert stock[loc[u]] == 0
                stock[loc[u]] = 1
                hand[loc[u]] = physics["chart"](u).index(v)
        for which, bits in ((spurs[1:], (1 << stops) - 1), (sides, smask)):
            for j, (u, v) in enumerate(which):
                assert stock[loc[v]] == 0
                stock[loc[v]] = 1
                phase = int(not (bits >> j & 1))
                hand[loc[u]] = (physics["chart"](u).index(v) + phase) % 3
                hand[loc[v]] = (physics["chart"](v).index(u) + phase) % 3
        stock[loc[S]] = 4
        hand[loc[S]] = physics["chart"](S).index(closer[1])
        stock[loc[M]] = 1 + 3 * ticks
        hand[loc[M]] = physics["chart"](M).index(G if aligned else 1577)
        stock[loc[G]] = 0
        hand[loc[G]] = physics["chart"](G).index(M if late else ref[2])
        for side, dest in ((1577, 1640 if guard else M), (2033, 1992)):
            if not stock[loc[side]]:
                hand[loc[side]] = physics["chart"](side).index(dest)
        hand[loc[C]] = physics["chart"](C).index(ref[-2])
        priority = baseline.copy()
        if rev:
            priority[loc[C]] = priority[loc[C]][::-1]
        bank = physics["Settlement"](
            replace(
                mesh,
                stock=stock,
                hand=hand,
                priority=priority,
                mask=np.zeros_like(mesh.mask),
            )
        ).advance()
        assert bank.settled and not bank.stock[mesh.sink]
        words = {}
        for i in np.flatnonzero(bank.credit + bank.debit):
            u = 2 * mesh.names[i // 2] + int(i) % 2
            w = bank.words(i).tobytes()
            for op in set(w):
                if op < 3:
                    assert mesh.near[i, op] == loc[physics["chart"](u)[op]]
            words[str(u)] = w.hex()
        out[label(key, stops, late, rev, ticks)] = words
    return out


if __name__ == "__main__":
    mode = next((flag for flag in ("--original", "--guard") if flag in sys.argv), None)
    if mode:
        sys.argv.remove(mode)
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    guard = mode != "--original"
    result = acquire(2, guard, mode is None)
    assert result == acquire(3, guard, mode is None)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = (
        HERE
        / {
            None: "aligned.json.gz",
            "--original": "books.json.gz",
            "--guard": "guard.json.gz",
        }[mode]
    )
    if sys.argv[1:]:
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Matched motor trials at both widths", len(result))
