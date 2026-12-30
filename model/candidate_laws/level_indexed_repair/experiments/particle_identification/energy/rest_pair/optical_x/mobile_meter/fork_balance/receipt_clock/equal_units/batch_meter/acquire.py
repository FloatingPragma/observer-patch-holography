"""Buy the two remaining bank balances after finishing one two-receiver clock survey."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MOBILE = HERE.parents[3]
CLOCK = run_path(str(MOBILE / "receipt_phase/acquire.py"))
LAB = CLOCK["FLIGHT"]
C, N, T, M, Z, P, W, Y = CLOCK["G"]["REMOTE"]
K, OUTLET_O, LINE = (CLOCK[key] for key in ("K", "O", "LINE"))
ROSTER = set((C, N, T, M, Z, P, W, Y, K, OUTLET_O, *LINE))
for u in tuple(ROSTER):
    ROSTER.update(CLOCK["G"]["PEERS"](u))

SINGLES = {
    label: ((u, 1),)
    for label, u in zip("CNTMZPWY", (C, N, T, M, Z, P, W, Y), strict=True)
}
BATCHES = {
    "blank": (),
    **SINGLES,
    "TT": ((T, 2),),
    "TN": ((T, 1), (N, 1)),
    "NN": ((N, 2),),
    "ZZ": ((Z, 2),),
    "ZC": ((Z, 1), (C, 1)),
    "3N": ((N, 3),),
    "WPZ": ((W, 1), (P, 1), (Z, 1)),
    "3C": ((C, 3),),
    "MTZ": ((M, 1), (T, 1), (Z, 1)),
    "mixed": tuple(
        zip((C, N, T, M, Z, P, W, Y), (7, 3, 5, 2, 4, 8, 9, 1), strict=True)
    ),
}


def price(lab, bank):
    b, i = lab.b, lab.ids[bank]
    action = np.asarray([i], dtype=np.int32)
    args = (
        ctypes.byref(lab.view),
        b.a.sink,
        b.a.bea,
        b.front.shape[1],
        action.ctypes.data,
        1,
    )
    start = b.credit + b.debit
    while True:
        status = lab.engine.mounted(*args)
        if status == 8:
            break
        assert status == 0
    spent = lab.pages(start)
    before = b.credit + b.debit
    # Explicit unpaid refusal, then one independent grant funds its next job.
    assert lab.engine.mounted(*args) == 8
    assert np.array_equal(before, b.credit + b.debit)
    lab.funds(bank, 1)
    lab.command([i])
    return dict(
        spent=spent,
        last=lab.ticket(bank),
        replacement=lab.pages(before),
        refusal=status,
    )


def survey(cut, buyer, doses, redeem=False):
    lab = LAB["Lab"](LAB["clone"](cut.b, cut.ids, roster=ROSTER), cut.ids)
    ids, b = lab.ids, lab.b
    lab.park(buyer)
    for u in (*LINE, K, Z, M):
        if b.stock[ids[u]] == 0:
            lab.funds(u, 1)
        assert b.stock[ids[u]] == 1
    graph = {
        u: [
            list(CLOCK["G"]["PEERS"](u)),
            [lab.names.get(int(v)) for v in b.priority[ids[u]]],
        ]
        for u in ROSTER
    }
    opening = lab.price_state((*LINE, K, Z, M))
    prior = b.credit + b.debit
    if redeem:
        b.stock[b.a.sink] -= 1
        lab.funds(buyer, 1)
    for u, count in doses:
        lab.funds(u, count)

    def clear_and_mark():
        while True:
            done = True
            for u in LINE:
                i = ids[u]
                jobs = int(b.stock[i]) - 1
                if jobs > 0:
                    lab.command([i] * jobs)
                    done = False
            if done:
                break
        for pilot in (K, Z):
            lab.funds(pilot, 3)
            lab.command([ids[pilot]] * 3)

    clear_and_mark()
    start = b.credit + b.debit
    setup = {
        str(u): b.words(ids[u])[prior[ids[u]] : start[ids[u]]].tobytes().hex()
        for u in graph
    }
    for _ in range(21 + 2 * 144):
        lab.funds(T, 1)
        clear_and_mark()
    books = lab.pages(start)
    banks = {key: price(lab, u) for key, u in (("M", M), ("Z", Z))}
    return dict(graph=graph, opening=opening, setup=setup, books=books, banks=banks)


def campaign(width, sense):
    tickets, cuts = CLOCK["flight"](width, sense)
    samples = {label: survey(cuts[P], P, dose) for label, dose in BATCHES.items()}
    samples["caught-P"] = survey(cuts[P], P, (), True)
    samples["blank-Y"] = survey(cuts[Y], Y, ())
    samples["caught-Y"] = survey(cuts[Y], Y, (), True)
    return dict(tickets=tickets, rows=samples)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("usage: python -IB acquire.py [--record]")
    archive = {}
    for width, sense in ((5, 1), (6, -1)):
        archive[f"{width}/{sense}"] = campaign(width, sense)
        print(width, sense, flush=True)
    data = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        out.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(out.read_bytes()) == data
