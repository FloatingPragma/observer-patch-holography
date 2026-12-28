"""Reverse a paid six-edge circulation, then inject a separately funded probe."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
JOINT = HERE.parents[1] / "joint"
native_ring = runpy.run_path(str(JOINT / "pair_line/ring/acquire.py"))
lab, sphere, ring = (native_ring[k] for k in ("lab", "sphere", "RING"))
prices = runpy.run_path(str(JOINT / "pair_line/acquire.py"))["prices"]
field, target = ring[1], ring[4]
catch, injector = 33358343, 32674310
merge, fresh = 32674309, 32674307
plus, minus, park = 32674332, 33360898, 32670725
stores = (*ring, catch, injector, merge, fresh, plus, minus)


def give(bank, ids, u):
    bank = sphere.reserve(bank, [ids[u]])
    sphere.advance_reserved(bank, [ids[u]], limit=0)
    return bank


def free(bank, count=None):
    frames = []
    while not bank.settled and (count is None or len(frames) < count):
        before = lab["counts"](bank)
        bank.advance(limit=1)
        if words := lab["delta"](bank, before):
            frames.append(words)
    return frames


def shot(bare, ids, reporters, sense, mode, donor, marked):
    hand = np.zeros_like(bare.a.hand)
    stock = np.zeros_like(bare.a.stock)
    masks = np.zeros_like(bare.a.mask)
    for i, u in enumerate(ring):
        side = sphere.chart(u).index(ring[(i + sense) % 6])
        hand[ids[u]] = (side + (mode == "sham")) % 3
    for u, v in ((plus, merge), (minus, merge), (merge, injector), (injector, target)):
        hand[ids[u]] = sphere.chart(u).index(v)
    for u in (*ring, plus, minus, merge, injector):
        stock[ids[u]] = 1
    masks[[ids[plus], ids[minus]]] = int(marked)
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=masks)
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    bank = give(cold, ids, field)
    lap = [] if mode == "sham" else free(bank, 6)
    clearing = free(bank) if mode == "late" else []

    def inspect():
        return dict(
            assay=lab["inventory"](bank, ids, reporters), work=prices(bank, ids, stores)
        )

    reference = inspect()
    bank = give(bank, ids, donor if donor is not None else park)
    before = lab["counts"](bank)
    if donor is not None:
        assert lab["mounted"](bank, [ids[u] for u in (donor, merge, injector)]) == 0
    admission = lab["delta"](bank, before)
    at_ring = inspect()
    frames = free(bank)
    assert bank.settled
    return dict(
        sense=sense,
        mode=mode,
        donor=donor,
        marked=marked,
        lap=lap,
        clearing=clearing,
        before=reference,
        admission=admission,
        atRing=at_ring,
        frames=frames,
        terminalWork=prices(bank, ids, [catch, fresh, injector]),
    )


def acquire(width):
    with gzip.open(JOINT / "recurring_charge/books.json.gz") as stream:
        reporters = json.load(stream)["reporters"]
    result = []
    for priority in range(2):
        bare, ids, roster = lab["apparatus"](
            width, priority, False, set(reporters) | set(stores) | {park}
        )
        shots = [
            shot(bare, ids, reporters, sense, mode, donor, marked)
            for sense in (1, -1)
            for mode in ("live", "sham", "late")
            for donor, marked in (
                (plus, True),
                (minus, True),
                (plus, False),
                (minus, False),
                (None, False),
            )
        ]
        result.append(dict(priority=priority, roster=roster, shots=shots))
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(5)
    assert data == acquire(9)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Both physical collars reproduced the ring, input, free flights and work readings."
    )
