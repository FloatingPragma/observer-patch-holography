"""Send one clocked query through a source whose earlier holding can be priced."""

from dataclasses import replace
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
from continuation import advance_reserved, reserve  # noqa: E402

physics, design, LAB = P["physics"], P["design"], P["LAB"]
S, C, PILOT, EMITTER = 1940, 160, 167, 1947


def pages(bank, loc):
    return {
        str(h): bank.words(i).tobytes().hex()
        for h, i in loc.items()
        if bank.credit[i] + bank.debit[i]
    }


def source_bids(bank, loc, home=S):
    result = []
    for n in (0, 1, 2):
        unit = {loc[home]: n}
        copy = reserve(bank, unit)
        begin = int(copy.credit[loc[home]] + copy.debit[loc[home]])
        advance_reserved(copy, unit)
        result.append(copy.words(loc[home])[begin:].tobytes().hex())
    return result


def run(mesh, loc, science, vacant, stimulus, launch, muted, bypass=()):
    reference, _, closing = design["find"]()
    backwards = closing[::-1]
    # Every direction is chosen before either source preparation.
    hand = np.zeros_like(mesh.hand)
    residents = set()
    for route in (backwards, reference, science):
        for old, u, v in zip(route, route[1:], route[2:]):
            assert u not in residents
            residents.add(u)
            hand[loc[u]] = physics["chart"](u).index(v)
    for u, v in ((EMITTER, S), (S, 2035), (C, PILOT)):
        hand[loc[u]] = physics["chart"](u).index(v)
    for u, v in zip(bypass, bypass[1:]):
        hand[loc[u]] = physics["chart"](u).index(v)
        residents.add(u)
    residents.update((EMITTER, S))
    residents.update(physics["chart"](EMITTER))
    masks = np.zeros_like(mesh.mask)
    masks[loc[C]] = 1
    stock = np.zeros_like(mesh.stock)
    stock[loc[S]] = int(not vacant)
    stock[loc[EMITTER]] = 1
    order = np.sort(np.where(mesh.near == mesh.sink, -1, mesh.near), axis=1)
    order[loc[C]] = [loc[u] for u in (417, 1601, PILOT)]
    bank = physics["Settlement"](
        replace(mesh, stock=stock, hand=hand, priority=order, mask=masks)
    ).advance()
    bids = [source_bids(bank, loc)]
    prep = {}
    if stimulus:
        bank = reserve(bank, {loc[EMITTER]: 3})
        advance_reserved(bank, {loc[EMITTER]: 1})
        prep = pages(bank, loc)
        # The two following issues restore the emitter's hand for interrogation.
        advance_reserved(bank, {loc[EMITTER]: 2})
    funded = {
        loc[u]: int(1 - bank.stock[loc[u]]) for u in residents if not bank.stock[loc[u]]
    }
    bank = reserve(bank, funded)
    advance_reserved(bank, funded)
    assert set(np.flatnonzero(bank.stock)) == {loc[u] for u in residents}
    assert all(bank.stock[loc[u]] == 1 for u in residents)
    assert bank.hand[loc[EMITTER]] == physics["chart"](EMITTER).index(S)
    bids.append(source_bids(bank, loc))
    prefix = pages(bank, loc)
    # Mount a local pilot after source preparation has cleared. No clock at
    # the source or synchronization convention enters 160's echo reading.
    pilot = {loc[PILOT]: 3 * 64}
    bank = reserve(bank, pilot)
    advance_reserved(bank, pilot, limit=0)
    protect = np.array([loc[C], loc[162], loc[164]])
    view = LAB["View"](*(getattr(bank, k).ctypes.data for k in LAB["FIELDS"]))
    while not bank.settled:
        ready = np.count_nonzero(bank.words(loc[C]) % 8 == 5) >= launch
        limits = np.array(
            [
                1 + int(ready and not muted and not bank.debit[loc[C]]),
                1 + int(bank.mask[loc[162]] and not bank.debit[loc[162]]),
                1,
            ]
        )
        held = np.maximum(bank.stock[protect] - limits, 0)
        bank.stock[protect] -= held
        try:
            error = LAB["native"]().advance(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                False,
                1,
            )
        finally:
            bank.stock[protect] += held
        assert not error
    assert not bank.stock[mesh.sink] and bank.stock.sum() == len(residents) + 192
    return {"bids": bids, "stimulus": prep, "prefix": prefix, "paid": pages(bank, loc)}


def acquire(width):
    ref, _, close = design["find"]()
    bases = design["base"]
    nodes = set(ref + close) | set(physics["chart"](EMITTER)) | {164}
    for path in bases.values():
        nodes.update(path)
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    out = {}
    for (sector, sense), science in bases.items():
        for vacant in (False, True):
            for stimulus in (False, True):
                for k, muted in ((2, False), (5, False), (2, True)):
                    key = f"{sector}/{sense}/{int(vacant)}/{int(stimulus)}/{k}/{int(muted)}"
                    out[key] = run(mesh, loc, science, vacant, stimulus, k, muted)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "source.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data), "matched source and guide settings on both Level 202 collars")
