"""Price the same two witness payments under both initial outlet directions at X."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[2]
    / "experiments/particle_identification/photon/charged_target/converted_pair/rest_probe"
)
BASE = run_path(str(SOURCE / "acquire.py"))
OPTICS, LAB = BASE["OPTICS"], BASE["LAB"]
X, R, L, P = (BASE[name] for name in ("X", "R", "L", "P"))
FINAL_RECEIVER = 32670725
END_FIELDS = (
    "stock",
    "hand",
    "page",
    "mask",
    "front",
    "known",
    "offer",
    "ack",
    "direct",
    "first",
)


def arms(width, sense, outlet):
    """Prepare both catch and blank with matched doors before applying any test."""
    original, ids = OPTICS["flight"](
        width, sense, "flight", X, assay=False, x_door=LAB["peers"](X).index(outlet)
    )
    mesh, _, launches = OPTICS["DRIVE"]["mount"](width, sense, "flight", "V-first")
    vacant = [ids[v] for v in (L, P, FINAL_RECEIVER)]
    assert not original.credit[vacant].any() and not original.debit[vacant].any()
    stock = mesh.stock.copy()
    stock[vacant] = 0
    mesh = replace(mesh, stock=stock, hand=original.a.hand.copy())
    settled = LAB["SP"]["Settlement"](mesh).advance()
    caught = BASE["finish"](settled, ids, launches)
    for key in ("hand", "credit", "debit", "mask", "page"):
        assert np.array_equal(getattr(caught, key), getattr(original, key))
    for i in np.flatnonzero(caught.credit + caught.debit):
        assert np.array_equal(caught.words(i), original.words(i))
    blank = LAB["SP"]["Settlement"](replace(mesh, hand=caught.hand.copy())).advance()
    delta = caught.stock.astype(int) - blank.stock
    assert np.flatnonzero(delta).tolist() == [ids[X]] and delta[ids[X]] == 1
    assert np.array_equal(caught.hand, blank.hand)
    return ids, blank, caught


def measure(bank, ids, outlet, occupied):
    # Paired clock readings at every named issue and receipt, relative to the
    # local books already at the cut. No opening service step enters the bill.
    beam = BASE["grant"](bank, ids, [R])
    tickets = [BASE["one"](beam, ids, R, X)]
    if occupied:
        tickets.append(BASE["one"](beam, ids, X, outlet))
    bids = [BASE["witness"](beam, ids, n) for n in (0, 1)]
    price = next(i for i, ticket in enumerate(bids) if ticket is not None)
    job = BASE["grant"](beam, ids, [R] * price)
    tickets.append(BASE["one"](job, ids, R, P))
    clear = LAB["reserve"](job, [])
    clear.advance()
    assert int(clear.debit.sum()) == int(job.debit.sum()) and clear.settled
    topups = []
    completions = []
    if not occupied:
        topups.append(X)
        after = BASE["finish"](clear, ids, [X])
        completions.append(BASE["archive_delta"](clear, after, ids))
        clear = after
    if occupied or outlet == L:
        topups.append(R)
        after = BASE["finish"](clear, ids, [R])
        completions.append(BASE["archive_delta"](clear, after, ids))
        clear = after
    assert int(clear.stock[clear.a.sink]) == 0
    return clear, dict(
        opening={
            k: [int(bank.credit[ids[u]]), int(bank.debit[ids[u]])]
            for k, u in dict(X=X, R=R, L=L, P=P, O=FINAL_RECEIVER).items()
        },
        probeAndJob=tickets,
        bids=bids,
        price=price,
        topups=topups,
        completionBooks=completions,
        total=1 + price + len(topups),
        allDelta=BASE["archive_delta"](bank, clear, ids),
    )


def acquire(width):
    rows = {}
    for sense in (-1, 1):
        for outlet in (R, L):
            ids, blank, caught = arms(width, sense, outlet)
            end_b, row_b = measure(blank, ids, outlet, False)
            end_c, row_c = measure(caught, ids, outlet, True)
            for key in END_FIELDS:
                assert np.array_equal(getattr(end_b, key), getattr(end_c, key)), key
            assert end_b.progress[0] % 2 == end_c.progress[0] % 2
            rows[f"{sense}/{outlet}"] = dict(blank=row_b, caught=row_c)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(4)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "readings.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    for key, trials in rows.items():
        print(key, [(name, row["price"], row["total"]) for name, row in trials.items()])
