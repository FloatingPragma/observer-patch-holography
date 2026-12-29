"""Test ordinary returns of a probe on two independently marked parked targets."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
BENCH = run_path(
    str(
        LAW
        / "experiments/particle_identification/joint/pair_line/return_scan/acquire.py"
    )
)
LAB, DRIVE = BENCH["LAB"], BENCH["DRIVE"]
peers = BENCH["peers"]
J, A, B, C = BENCH["SITES"]
D = BENCH["D"]
F = peers(B)[0]
Z = peers(C)[0]
OBS = (J, A, B, C, D, F, Z)
PAIRS = ((0, 3), (1, 3))
PLAN = "7f5c0319c2e1823cc2b05cc7d718a65b3356df9fc6311d909b14e2728a1a6fff"


def reserve_and_settle(bank, ids, grants):
    grants = [ids[u] for u in grants]
    child = LAB["reserve"](bank, grants)
    LAB["admit"](child, grants)
    assert child.settled
    return child


def price(bank, ids, u):
    index = ids[u]
    child = LAB["reserve"](bank, [index, index])
    for cost in range(3):
        if cost:
            LAB["admit"](child, [index], limit=0)
        if LAB["ATTEMPT"](child, index):
            word = int(child.words(index)[-1])
            assert word & 7 < 3
            peer = peers(u)[word & 7]
            answer = int(child.words(ids[peer])[-1])
            assert 3 <= answer & 7 < 6 and answer >> 3 == word >> 3
            return [cost, word, answer]
    raise AssertionError("Two grants did not pay the requested task.")


def snapshot(bank, ids):
    indices = [list(combinations(range(5), 2)).index(pair) for pair in PAIRS]
    reports = {}
    for u in OBS:
        copies = []
        for k in indices:
            word = int(bank.page[ids[u], k])
            if word:
                home, lane = bank.a.address((word & 0xFFFFFFFF) - 1)
                copies.append([2 * int(home) + lane, word >> 32])
            else:
                copies.append(None)
        reports[str(u)] = dict(credit=int(bank.credit[ids[u]]), copies=copies)
    books = LAB["book"](bank)
    encoded = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    return dict(
        books={str(u): books.get(u, "") for u in (*OBS, 1940)},
        reports=reports,
        fullBookCount=len(books),
        fullBookSHA256=sha256(encoded).hexdigest(),
    )


def opening(width, sense, codes, first):
    mesh, ids, starts = DRIVE["mount"](width, sense, "flight", "V-first")
    assert starts == [1940] and len({*OBS, 1940}) == 8
    stock, hand, marks = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    assert not marks.any()
    stock[ids[B]], stock[ids[F]], stock[ids[C]] = 0, 1, 0
    assert stock[ids[A]] == 0 and stock[ids[J]] == 1
    for u, v in ((D, A), (F, B), (A, J), (B, J), (J, first), (C, Z)):
        hand[ids[u]] = peers(u).index(v)
    for u, value in ((1940, codes[0]), (F, codes[1]), (A, 8), (B, 8), (J, 4)):
        marks[ids[u]] = value
    cold = LAB["SP"]["Settlement"](
        replace(mesh, stock=stock, hand=hand, mask=marks)
    ).advance()
    assert cold.settled and not LAB["book"](cold)
    return reserve_and_settle(cold, ids, [*starts, F]), ids


def run(width):
    rows = {}
    for sense in (-1, 1):
        for codes in ((1, 2), (2, 1)):
            for first in (A, B):
                ready, ids = opening(width, sense, codes, first)
                hit = reserve_and_settle(ready, ids, [J])
                ends = {}
                for label, grants in (
                    ("none", []),
                    ("target", [first]),
                    ("catcher", [C]),
                    ("both", [first, C]),
                ):
                    child = reserve_and_settle(hit, ids, grants)
                    ends[label] = snapshot(child, ids)
                key = f"{sense}/{codes[0]}/{first}"
                rows[key] = dict(
                    before=snapshot(ready, ids),
                    after=snapshot(hit, ids),
                    end=ends,
                    prices={
                        name: {str(u): price(bank, ids, u) for u in (A, B, C)}
                        for name, bank in (("before", ready), ("after", hit))
                    },
                    blank=snapshot(reserve_and_settle(ready, ids, []), ids),
                )

    def roster(u, ports):
        return [
            2 * int(ready.a.names[v // 2]) + int(v % 2)
            if 0 <= v < ready.a.sink
            else None
            for v in ports[ids[u]]
        ]

    return dict(
        rows=rows,
        rosters={
            str(u): [roster(u, ready.near), roster(u, ready.priority)] for u in OBS
        },
        sites=list(OBS),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    options = cli.parse_args()
    if not __debug__:
        cli.error("Enable checks.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    data = {width: run(width) for width in (3, 4)}
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if options.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload
    print(
        "Replayed eight preparations and thirty-two continuing challenges on each collar."
    )
