"""Turn one or two paid markers around the same six physical sites on Level 202."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
sphere = runpy.run_path(str(PARTICLES / "energy/recoil/sphere.py"))
lab = runpy.run_path(str(PARTICLES / "matter/signed/repeated_incidence/acquire.py"))
peers, native_map = sphere["chart"], sphere["native_map"]
with (HERE.parent / "readings.json").open() as file:
    RING = json.load(file)["hexagon"]


def acquire(width):
    inner = {2 * h + lane for h in RING for lane in (0, 1)}
    cover = set(inner)
    for _ in range(width):
        cover |= {v for u in cover for v in peers(u)}
    mesh = native_map(cover)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    names = {i: u for u, i in ids.items()}
    watch = inner | {v for u in inner for v in peers(u)}
    roster = {}
    for u in watch:
        outgoing = list(peers(u))
        assert all(mesh.near[ids[u], j] == ids[v] for j, v in enumerate(outgoing))
        donors = [names[int(v)] for v in mesh.priority[ids[u]] if v >= 0]
        roster[str(u)] = [outgoing, donors]
    cases = {}
    for sense in (1, -1):
        stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
        for i, h in enumerate(RING):
            for lane in (0, 1):
                u = 2 * h + lane
                v = 2 * RING[(i + sense) % 6] + 1 - lane
                stock[ids[u]] = 1
                hand[ids[u]] = peers(u).index(v)
        for start in range(6):
            for gap in (0, 1, 2, 3):
                sources = [2 * RING[start]]
                if gap:
                    sources.append(2 * RING[(start + gap) % 6])
                for marked in (0, 1):
                    tags = np.zeros_like(mesh.mask)
                    for j, v in enumerate(sources):
                        tags[ids[v]] = marked * (1 << j)
                    bank = sphere["Settlement"](
                        replace(mesh, stock=stock.copy(), hand=hand.copy(), mask=tags)
                    )
                    grants = [ids[v] for v in sources]
                    bank = sphere["reserve"](bank, grants)
                    sphere["advance_reserved"](bank, grants, limit=0)
                    frames = []
                    for _ in range(6):
                        before = lab["counts"](bank)
                        bank.advance(limit=1)
                        frame = lab["delta"](bank, before)
                        assert all(int(u) in watch for u in frame)
                        frames.append(frame)
                    cases[f"{sense}/{start}/{gap}/{marked}"] = frames
    return dict(ring=RING, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(2)
    assert data == acquire(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("96 single- and two-marker exposures reproduce on both Level 202 collars.")
