"""Put a payment actually returned by X into the original restored work assay."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CYCLE = run_path(str(HERE.parent / "acquire.py"))
J, X = CYCLE["J"], CYCLE["X"]
SITES = CYCLE["SITES"]
copy_bank = CYCLE["copy_bank"]
Exposure = CYCLE["Exposure"]
meter = CYCLE["ASSAY"]["meter"]
MODES = ("released", "held_at_j", "collected_at_x", "replacement")


def acquire(width, sense):
    original, ids, launch = CYCLE["TRAP"]["mounted"](width, sense, "flight", X)
    names = {i: u for u, i in ids.items()}
    ex = Exposure(original, ids)
    initial = ex.local()
    # Each supplied commissioning unit has its own ordinary job and collection.
    receipts = [ex.grant(J), ex.grant(J), ex.grant(J, intercept=True)]
    assert receipts[-1]["tickets"][-1][:2] == [X, J]
    assert receipts[-1]["parked"][-1][1] == J
    receipts.extend(ex.grant(u) for u in (J, J, X, X))
    ex.park(X)  # Retire the old resident, separately from the return held at J.
    assert ex.b.hand[ids[J]] == 2 and ex.b.hand[ids[X]] == 0
    original_sink = int(original.stock[original.a.sink])
    common = ex.local()
    assert ex.b.stock[ex.b.a.sink] - original_sink == 8
    reference = copy_bank(original, ids)
    meter(reference, ids, names, (1, 1))
    rows = {}
    for mode in MODES:
        lab = Exposure(ex.b, ids)
        delivered = None
        if mode != "held_at_j":
            if mode != "replacement":
                # Redeem the one selected J custody receipt at its original home.
                lab.b.stock[lab.b.a.sink] -= 1
            delivered = lab.grant(J)
            assert [t[:2] for t in delivered["tickets"]] == [[J, X]]
        if mode == "collected_at_x":
            lab.park(X)
        filled = mode in ("released", "replacement")
        assert lab.b.stock[ids[X]] == int(filled)
        if mode != "held_at_j":
            assert np.array_equal(lab.b.hand, original.hand)
            expected = original.stock[:-1].copy()
            expected[ids[X]] = int(filled)
            assert np.array_equal(lab.b.stock[:-1], expected)
        bills = {}
        restored = {}
        for bids in CYCLE["TRAP"]["menus"](1, int(filled)):
            cp = copy_bank(lab.b, ids)
            stages = meter(cp, ids, names, bids)
            key = f"{bids[0]}/{bids[1]}"
            bills[key] = stages
            restored[key] = [
                np.array_equal(cp.stock[:-1], reference.stock[:-1]),
                np.array_equal(cp.hand, reference.hand),
                int(cp.progress[0]) % 2,
            ]
            assert cp.stock[cp.a.sink] == lab.b.stock[lab.b.a.sink]
            if mode != "held_at_j" and bids == (1, 2 - int(filled)):
                assert restored[key] == [True, True, int(reference.progress[0]) % 2]
        rows[mode] = dict(
            delivered=delivered,
            local=lab.local(),
            sink_increase=int(lab.b.stock[lab.b.a.sink]) - original_sink,
            bills=bills,
            restored=restored,
            opening_lane=int(lab.b.progress[0]) % 2,
        )
    return dict(
        launch=launch, initial=initial, preparation=receipts, common=common, rows=rows
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for sense in (-1, 1):
        narrow, wide = (acquire(w, sense) for w in (3, 4))
        assert narrow == wide
        data[str(sense)] = wide
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Both real returns, empty and substitute controls reproduced on both original work collars."
    )
