"""Measure four independently payable jobs before and after the same optical probe."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import hashlib
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROBE = (
    HERE.parents[3]
    / "particle_identification/photon/charged_target/converted_pair/rest_probe"
)
BASE = run_path(str(PROBE / "acquire.py"))
OPEN, LAB, X, R, L, D = (BASE[k] for k in ("OPTICS", "LAB", "X", "R", "L", "D"))
SITES = (X, R, L, D)
PLAN = "d38d79f0641811c13e35d24ca60bf04174dd4f1cf50fd00da66595251374eb02"


def clocks(b, ids, sites):
    return {u: [int(b.credit[ids[u]]), int(b.debit[ids[u]])] for u in sites}


def test(bank, ids, home):
    payees = LAB["peers"](home)
    local = [home, *payees]
    before = clocks(bank, ids, local)
    u = ids[home]
    child = LAB["reserve"](bank, [u] * 4)
    frames = []
    counts = {v: sum(n) for v, n in before.items()}
    for g in range(5):
        if g:
            LAB["admit"](child, [u], limit=0)
        while LAB["paid"](child, ids, home) is not None:
            pass
        frame = {}
        for v in local:
            books = child.words(ids[v])
            if len(books) != counts[v]:
                frame[v] = books[counts[v] :].tobytes().hex()
            counts[v] = len(books)
        frames.append(frame)
    return dict(start=before, bids=frames)


def census(bank, ids):
    return {v: test(bank, ids, v) for v in SITES}


def prepare(width, sense, exit_site):
    b, ids = OPEN["flight"](
        width, sense, "flight", X, assay=False, x_door=LAB["peers"](X).index(exit_site)
    )
    mesh, others, _ = OPEN["DRIVE"]["mount"](width, sense, "blank", "V-first")
    assert others == ids
    hand = (b.a.hand + b.debit) % 3
    bare = LAB["SP"]["Settlement"](
        replace(mesh, hand=hand.astype(mesh.hand.dtype))
    ).advance()
    assert bare.settled and not LAB["book"](bare)
    direct = BASE["grant"](bare, ids, [X])
    direct.advance()
    assert direct.settled and not LAB["book"](direct)
    # Preparation check; no stock/hand arrays are inputs to the price reader.
    assert np.array_equal(direct.stock, b.stock) and np.array_equal(direct.hand, b.hand)
    assert np.array_equal(bare.hand, b.hand)
    return ids, {"optical": b, "direct": direct, "vacant": bare}


def take(width):
    rows = {}
    for sense in (-1, 1):
        for exit_site in (R, L, D):
            ids, starts = prepare(width, sense, exit_site)
            for name, b in starts.items():
                cuts = [census(b, ids)]
                probe = BASE["grant"](b, ids, [R])
                events = [BASE["one"](probe, ids, R, X)]
                cuts.append(census(probe, ids))
                if name != "vacant":
                    events.append(BASE["one"](probe, ids, X, exit_site))
                else:
                    start = int(probe.debit.sum())
                    probe.advance()
                    assert probe.settled and int(probe.debit.sum()) == start
                cuts.append(census(probe, ids))
                rows[f"{sense}/{exit_site}/{name}"] = dict(
                    past={u: b.words(ids[u]).tobytes().hex() for u in SITES},
                    events=events,
                    cuts=cuts,
                )
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    assert hashlib.sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as h:
            h.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "36 ordinary single-incidence runs, 432 four-port/local-clock assays, collars 3 and 4."
    )
