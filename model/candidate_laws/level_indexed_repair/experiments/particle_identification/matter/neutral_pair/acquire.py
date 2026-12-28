"""Reacquire both one-payment primes, the closed-cut flights and working interrogations."""

from dataclasses import replace
from functools import cache
from pathlib import Path
import argparse
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "outlets/full"))
from run import chart, drain, native_map
from continuation import reserve, advance_reserved
from engine import Settlement

A, B = 1841, 332
ARC1 = (A, 328, 335, B)
ARC2 = (A, 1846, 1843, B)
SIDE = 369
TRAP = 345
TASK = 350
MODES = {
    "A": [[A]],
    "B": [[B]],
    "off": [],
    "together": [[A, B]],
    "A-B": [[A], [B]],
    "B-A": [[B], [A]],
}


@cache
def setup(radius, ascending):
    medium = set(ARC1 + ARC2 + (SIDE,))
    occupied = medium - {328}
    vicinity = set(medium)
    for _ in range(2):
        vicinity |= {v for u in vicinity for v in chart(u) if not drain(v // 2)}
    query = sorted(vicinity - medium)
    envelope = set(medium)
    for _ in range(radius):
        envelope |= {v for u in envelope for v in chart(u) if not drain(v // 2)}
    mesh, _ = native_map(envelope)
    indices = {h: i for i, h in enumerate(mesh.names)}

    def loc(u):
        return 2 * indices[u // 2] + u % 2

    stock = np.zeros_like(mesh.stock)
    for u in occupied:
        stock[loc(u)] = 1
    hand = mesh.hand.copy()
    for u, v in (
        (A, 328),
        (SIDE, 328),
        (328, 335),
        (335, B),
        (1846, 1843),
        (1843, B),
        (B, TRAP),
        (TRAP, TASK),
    ):
        hand[loc(u)] = chart(u).index(v)
    assert chart(A)[(hand[loc(A)] + 1) % 3] == 1846
    if ascending:
        priority = np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
    else:
        priority = mesh.priority
    return replace(mesh, stock=stock, hand=hand, priority=priority), loc, query


def snapshot(bank):
    return bank.debit + bank.credit


def books(bank, previous, rosters):
    rows = {}
    for i in map(int, np.flatnonzero(snapshot(bank) != previous)):
        u = 2 * bank.a.names[i // 2] + i % 2
        roster = [
            2 * bank.a.names[v // 2] + int(v) % 2 for v in bank.priority[i] if v >= 0
        ]
        assert set(roster) == {v for v in chart(u) if not drain(v // 2)}
        rosters[str(u)] = [chart(u), roster]
        word = bank.words(i)[previous[i] :].tobytes()
        for b in word:
            if b % 8 < 3 and bank.near[i, b % 8] == bank.a.sink:
                assert drain(chart(u)[b % 8] // 2), "Unrepresented working payee"
        rows[str(u)] = word.hex()
    return rows


def run(radius, ascending, early, mode, rosters):
    mesh, loc, query = setup(radius, ascending)
    donor = A if early == "A" else SIDE
    base = Settlement(mesh).advance()
    grants = [loc(u) for packet in MODES[mode] for u in packet]
    bank = reserve(base, [loc(donor), *grants])
    previous = snapshot(bank)
    advance_reserved(bank, [loc(donor)])
    assert bank.settled
    prime = books(bank, previous, rosters)
    frames = []
    for packet in MODES[mode]:
        previous = snapshot(bank)
        advance_reserved(bank, [loc(u) for u in packet])
        assert bank.settled
        frames.append(books(bank, previous, rosters))
    previous = snapshot(bank)
    single = reserve(bank, [loc(TRAP)])
    advance_reserved(single, [loc(TRAP)])
    queried = [loc(u) for u in query]
    all_sites = reserve(bank, queried)
    advance_reserved(all_sites, queried)
    assert all_sites.settled and single.settled
    assert all(all_sites.stock[u] == 1 for u in queried)
    return dict(
        prime=prime,
        flight=frames,
        task=books(single, previous, rosters),
        inventory=books(all_sites, previous, rosters),
    )


def collect():
    all_trials = {}
    archive_rosters = {}
    for radius in (8, 10):
        for ascending in (0, 1):
            rosters = {}
            for early in ("A", "other"):
                for mode in MODES:
                    key = f"{ascending}/{early}/{mode}"
                    outcome = run(radius, ascending, early, mode, rosters)
                    if radius == 8:
                        all_trials[key] = outcome
                    else:
                        assert outcome == all_trials[key]
            if radius == 8:
                archive_rosters[ascending] = rosters
            else:
                assert rosters == archive_rosters[ascending]
    return dict(
        rosters=archive_rosters,
        trials=all_trials,
        arcs=[ARC1, ARC2],
        donors=[A, SIDE],
        trap=TRAP,
        task=TASK,
        near=sorted(set(ARC1 + ARC2 + (SIDE,))),
        query=setup(8, 0)[2],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(archive.read_bytes())
    print(
        "Verified 24 primed histories and 48 independent paid interrogations on both collars."
    )
