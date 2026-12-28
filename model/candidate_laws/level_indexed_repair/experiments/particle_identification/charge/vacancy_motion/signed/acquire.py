"""Read the 85-reporter charge and a separate paid probe of the same four-stop shortage."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE.parent / "acquire.py"))
lab, sphere = base["lab"], base["sphere"]
old_ring, old_rim = base["RING"], base["RIM"]
ring = old_ring[1:] + old_ring[:1]
rim = old_rim[1:] + old_rim[:1]
terminal, spectator, final_pilot = rim[-1], 32674318, 32670723
stops = (*ring[::2], terminal)
pilots = (*rim[::2], final_pilot)
sites = (*ring, terminal, spectator)
next_door = dict(
    zip(
        (*ring, *pilots, terminal),
        (*ring[1:], terminal, *stops, final_pilot),
        strict=True,
    )
)


def payments(bank, limit=None):
    frames = []
    while not bank.settled and (limit is None or len(frames) < limit):
        before = lab["counts"](bank)
        bank.advance(limit=1)
        if frame := lab["delta"](bank, before):
            frames.append(frame)
    return frames


def pulse(parent, actor):
    child = sphere.reserve(parent, [actor])
    sphere.advance_reserved(child, [actor], limit=0)
    return child


def shot(bare, ids, reporters, balanced, missing):
    stock = np.zeros_like(bare.a.stock)
    stock[bare.a.active] = 1
    hand = np.zeros_like(bare.a.hand)
    for u, v in next_door.items():
        slot = sphere.chart(u).index(v)
        assert bare.near[ids[u], slot] == ids[v]
        hand[ids[u]] = slot
    holes = set(stops[1:])
    if missing:
        holes.add(stops[0])
    elif balanced:
        holes.add(spectator)
    for u in holes:
        stock[ids[u]] = 0
    bank = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert bank.settled and not lab["counts"](bank).any()
    cuts = []
    for i, pilot in enumerate(pilots):
        frames = []
        if i:
            bank = pulse(bank, ids[pilots[i - 1]])
            frames = payments(bank)
        cuts.append(
            dict(
                science=frames,
                assay=lab["inventory"](bank, ids, reporters),
                prices=[lab["challenge"](bank, ids, u) for u in sites],
                probe=payments(pulse(bank, ids[pilot]), 2),
            )
        )
    return dict(holes=sorted(holes), cuts=cuts)


def run(width):
    with gzip.open(base["ring_lab"]["PRIOR"] / "books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    cases = {}
    for p in (0, 1):
        bank, ids, _ = lab["apparatus"](width, p, False, reporters)
        for balanced in (0, 1):
            cases[f"{p}/{balanced}"] = [
                shot(bank, ids, reporters, balanced, short) for short in (False, True)
            ]
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Eight histories, four full signed inventories and paid pulse comparisons each; collars 5/9 agree."
    )
