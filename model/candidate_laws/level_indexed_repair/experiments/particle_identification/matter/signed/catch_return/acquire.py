"""Acquire restored single-source calibrations and individual local discharge jobs."""

import gzip
import json
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CATCH = HERE.parents[2] / "photon/charged_target/converted_pair"
M = run_path(str(CATCH / "moving_charge.py"))
OPEN, LAB, EXP = (M[k] for k in ("OPEN", "LAB", "EXP"))
RING = M["RING"]
X, N = M["X"], M["N"]


def cash(bank, ids, u):
    before = EXP["assay"](bank, ids, u)
    b = LAB["reserve"](bank, [ids[u]] * 5)
    watchers = [u, *LAB["peers"](u)]

    def clocks():
        return {v: [int(b.debit[ids[v]]), int(b.credit[ids[v]])] for v in watchers}

    start = clocks()
    used = 0
    # Force at least one payout, finish on door zero with exactly one resident.
    for _ in range(4):
        if LAB["paid"](b, ids, u) is None:
            LAB["admit"](b, [ids[u]], limit=0)
            used += 1
            if LAB["paid"](b, ids, u) is None:
                LAB["admit"](b, [ids[u]], limit=0)
                used += 1
                assert LAB["paid"](b, ids, u)
        if b.hand[ids[u]] == 0 and b.stock[ids[u]] == 1:
            break
    end = clocks()
    return dict(
        before=before,
        after=EXP["assay"](b, ids, u),
        grants=used,
        words={
            v: [*start[v], b.words(ids[v])[sum(start[v]) : sum(end[v])].tobytes().hex()]
            for v in watchers
        },
    )


def expose(parked, ids, order):
    b = LAB["reserve"](parked, [ids[X]])
    LAB["admit"](b, [ids[X]], limit=0)

    def panels():
        return {u: cash(b, ids, u) for u in RING}

    initial = panels()
    path = []
    for u, v in zip(order, (*order[1:], X), strict=True):
        credit = int(b.credit[ids[v]])
        total = int(b.debit.sum())
        while not b.settled and int(b.credit[ids[v]]) == credit:
            b.advance(limit=1)
        if int(b.credit[ids[v]]) == credit:
            assert not path
            break
        assert b.credit[ids[v]] == credit + 1 and int(b.debit.sum()) == total + 1
        path.append([u, v, int(b.words(ids[u])[-1]), int(b.words(ids[v])[-1])])
    return dict(initial=initial, final=panels(), path=path)


def take(width):
    parked, ids = OPEN["flight"](width, 1, "flight", X, assay=False)
    doses = {str(u): [u] * 40 for u in RING}
    standards = OPEN["FLUX"]["batches"](parked, ids, RING, RING * 3, doses)
    runs = {
        f"{s}/{case}/{target}": expose(
            *OPEN["flight"](width, s, case, target, assay=False), RING
        )
        for s in (-1, 1)
        for case, target in (("flight", X), ("last", X), ("flight", N), ("blank", X))
    }
    return dict(standards=standards, rows=runs)


def reverse(width):
    rows = {}
    order = (X, *RING[:0:-1])
    for sense in (-1, 1):
        for case, target in (("flight", X), ("last", X), ("flight", N), ("blank", X)):
            mesh, ids, starts = OPEN["DRIVE"]["mount"](width, sense, case, "V-first")
            hand = mesh.hand.copy()
            for u, v in zip(order, (*order[1:], X), strict=True):
                hand[ids[u]] = LAB["peers"](u).index(v)
            hand[ids[OPEN["D"]]] = LAB["peers"](OPEN["D"]).index(target)
            cold = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
            assert cold.settled and not LAB["book"](cold)
            funds = [ids[u] for u in starts]
            parked = LAB["reserve"](cold, funds)
            LAB["admit"](parked, funds)
            ref, _ = OPEN["flight"](width, sense, case, target, assay=False)
            books = LAB["book"](parked)
            assert parked.settled and books == LAB["book"](ref)
            assert (ref.stock == parked.stock).all()
            walk = OPEN["DRIVE"]["READ"]["path_of"](books, starts[0]) if starts else []
            raw = EXP["RIG"]["serialize"](books, walk)
            rows[f"{sense}/{case}/{target}"] = dict(
                expose(parked, ids, order),
                prefix=sha256(bytes.fromhex(raw[:-4])).hexdigest(),
                capture_ticket=raw[-4:],
            )
    return rows


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in (
        [],
        ["--record"],
        ["--reverse"],
        ["--reverse", "--record"],
    ):
        raise SystemExit(
            "Enable assertions. --reverse runs the reversed guide; --record creates its missing archive."
        )
    acquire = reverse if "--reverse" in args else take
    data = acquire(3)
    assert acquire(4) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("reversed.json.gz" if acquire is reverse else "books.json.gz")
    if "--record" in args and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Eight pairs of discharge panels matched on both collars.")
