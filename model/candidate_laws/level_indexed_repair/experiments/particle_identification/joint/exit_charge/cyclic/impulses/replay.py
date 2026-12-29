"""Reacquire a tied pair on the native collars and a new whole Level 1 series."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1] / "return_clock/continuing_calibration"
READ = runpy.run_path(str(HERE / "continuing.py"))
BIG = runpy.run_path(str(LAB / "acquire.py"))
SMALL = runpy.run_path(str(HERE.parent / "levels/acquire.py"))


def swap_check():
    original = READ["load"](LAB / "books.json.gz")
    # Change only the order of the grants on releases 68 and 69.
    controls = []
    for width in (10, 14):
        assert original == normalize(BIG["acquire"](width))
        runner = runpy.run_path(str(LAB / "acquire.py"))
        sources = runner["SOURCES"]
        sources[67], sources[68] = sources[68], sources[67]
        controls.append(normalize(runner["acquire"](width)))
    other, twin = controls
    assert twin == other
    ring = original["ring"]
    assert other["initial"] == original["initial"] and other["roster"] == original["roster"]
    for j, (a, b) in enumerate(zip(original["frames"], other["frames"], strict=True)):
        changed = {int(u) for u in a.keys() | b.keys() if a.get(u) != b.get(u)}
        assert (bool(changed) == (j in (67, 68))) and changed <= set(ring)
    return other["frames"][67:69]


def normalize(data):
    return json.loads(json.dumps(data))


def small(sources):
    chart, ring, rim, _, _ = SMALL["check"]["mounting"]()
    mesh = SMALL["prepare"](1, placement=1, stock=1)
    stock = np.zeros_like(mesh.stock)
    stock[list(ring)] = 1
    hands = np.zeros_like(mesh.hand)
    for i, u in enumerate(ring):
        hands[u] = chart[u].index(ring[(i + (1 if i % 3 < 2 else -1)) % 6])
    start = SMALL["Settlement"](
        replace(mesh, hand=hands, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert start.settled and not (start.credit + start.debit).any()
    # Use the same input word, never reset a chamber or its catchers.
    service = BIG["S"]
    funds = [ring[i] for i in sources]
    bank = service.reserve(start, funds)
    roster = {}
    frames = []
    for fund in funds:
        before = bank.credit + bank.debit
        service.advance_reserved(bank, [fund])
        assert bank.settled
        frame = {}
        for j in np.flatnonzero(bank.credit + bank.debit != before):
            u = int(j)
            doors = [int(v) for v in bank.near[u]]
            slots = [int(v) for v in bank.priority[u] if v >= 0]
            assert roster.setdefault(u, [doors, slots]) == [doors, slots]
            frame[u] = bank.words(j)[before[j]:].tobytes().hex()
        frames.append(frame)
    return dict(ring=ring, rim=rim, sources=sources, roster=roster,
                frames=frames, collectors=[int(mesh.sink)])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {"swapped": swap_check(), "small": small(BIG["SOURCES"])}
    alternate = BIG["SOURCES"].copy()
    alternate[59], alternate[60] = alternate[60], alternate[59]
    replay = small(alternate)
    assert replay["roster"] == data["small"]["roster"]
    for j, (a, b) in enumerate(zip(replay["frames"], data["small"]["frames"], strict=True)):
        changed = {u for u in a.keys() | b.keys() if a.get(u) != b.get(u)}
        assert changed == ({2, 13, 14} if j in (59, 60) else set())
    extended = small(BIG["SOURCES"] + [1, 4, 0, 3, 5, 2] * 12)
    assert extended["frames"][:72] == data["small"]["frames"]
    for name, result in (("serial", data), ("long", extended)):
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as target:
                target.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
    print("Both orders, on collars 10 and 14, and the complete Level 1 series agree.")
