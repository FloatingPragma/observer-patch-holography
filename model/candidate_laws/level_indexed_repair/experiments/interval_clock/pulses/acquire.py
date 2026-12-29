"""One optical train per bank. Let the target pay with bounded delay."""

import argparse
from dataclasses import replace
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

LAB_DIR = HERE.parents[1] / "particle_identification/photon/charged_target/pulse_dates"
BASE = runpy.run_path(str(LAB_DIR / "acquire.py"))
LAB, RIG, NEAR = (BASE[s] for s in ("LAB", "RIG", "NEAR"))
A, B, T, W, H = (BASE[s] for s in ("A", "B", "T", "W", "H"))
TRAINS = {key: items[1:] for key, items in BASE["TRAINS"].items() if items}
AMBIGUOUS = (
    (1, "two", (8, 11)), (1, "three", (12,)),
    (0, "three", (4,)), (0, "irregular", (3, 13)),
    (2, "three", (8, 13)), (2, "irregular", (4,)),
)


@lru_cache(maxsize=3)
def opening(width, door, origin, tagged, instrument=False):
    sign = (1, -1, 0)[door]
    a, ids = LAB["setup"](width, 1, sign, "flight", A)
    hand, mask, stock = a.hand.copy(), a.mask.copy(), a.stock.copy()
    assert not mask.any() and int(hand[ids[T]]) == door
    for u, v in ((B, T), (H, B)):
        hand[ids[u]] = NEAR(u).index(v)
    if instrument:
        hand[ids[B]] = NEAR(B).index(H)
    if tagged:
        mask[ids[T]], mask[ids[W]], mask[ids[H]] = 1, 4, 2
    stock[ids[1940 if origin == "flight" else A]] += 1
    a = replace(a, stock=stock, hand=hand, mask=mask)
    if instrument:
        a, f = registration(a, ids[H], ids[W])
        ids = {site: int(f[i]) for site, i in ids.items()}
        assert ids[H] == 0 and ids[W] == a.bea
        assert all(a.address(i) == [str(s//2), s % 2] for s, i in ids.items())
    bank = LAB["SP"]["Settlement"](a)
    if origin == "flight":
        original = RIG["ARCHIVE"][str(A)]["trials"][f"1/{sign}/flight"]["science"]
        path = BASE["READ"]["path_of"](original, 1940)
        assert len(path) == 5164 and path[-3:] == [A, T, NEAR(T)[door]]
        assert not {B, H, W, T}.intersection(path[:-2])
        bank.advance(limit=len(path)-2)
        words = LAB["book"](bank)
        assert BASE["READ"]["path_of"](words, 1940) == path[:-1]
        for u, raw in words.items():
            ref = bytes.fromhex(original[str(u)])
            # The upstream ledger includes the target's first payout.
            # For door zero the receiving end is A, already on the path.
            assert bytes.fromhex(raw) == (ref[:-1] if u in (T, path[-1]) else ref), u
    else:
        assert origin == "local"
        bank.advance(limit=2)
        assert BASE["READ"]["path_of"](LAB["book"](bank), A) == [A, T]
    assert bank.credit[ids[T]] == 1 and not bank.debit[ids[T]]
    return bank, ids


def expose(width, door, origin, turns, lag=(), tagged=False, wait=False, timer=None):
    base, ids = opening(width, door, origin, tagged, timer is not None)
    extra = {ids[A]: 9, ids[B]: 39}
    if tagged:
        extra[ids[H]] = 1
    if timer:
        assert not tagged and timer in ("before", "after", "odd", "even")
        extra[ids[H]] = 26
    bank = LAB["reserve"](base, extra)
    LAB["admit"](bank, extra, limit=0)
    active = {A, B, H, T, W}
    for u in (A, B, H, T):
        active.update(NEAR(u))
    names = {ids[u]: u for u in active}
    before = base.credit+base.debit
    reports = []

    def pay(u, n=1):
        for _ in range(n):
            assert LAB["ATTEMPT"](bank, ids[u])
            if u == T and len(reports) < bank.credit[ids[W]]:
                value = int(bank.page[ids[W], 0])
                date, author = divmod(value, 1 << 32)
                reports.append([names[author-1], date] if value else None)

    arrived, paid = 0, 0

    def reply():
        nonlocal arrived, paid
        arrived += 1
        limit = (17 if arrived == 17 else 0) if wait else arrived-int(arrived in lag)
        pay(T, limit-paid)
        paid = limit

    reply()
    for tick in range(1, 14):
        if tagged and tick == 3:
            pay(H)
        late = timer == "after" or timer == ("odd" if tick % 2 else "even")
        if timer:
            pay(B)
            if not late:
                pay(H, 3)
            pay(B, 2)
        else:
            pay(B, 3)
        reply()
        if late:
            pay(H, 3)
        if tick in turns:
            pay(A, 3)
            reply()
    assert arrived == paid == 17 and not LAB["ATTEMPT"](bank, ids[T])
    changed = np.flatnonzero(bank.credit + bank.debit != before)
    words = {names[u]: bank.words(u)[before[u]:].tobytes().hex() for u in changed}
    assert int(bank.credit[ids[W]]) == len(reports)
    assert sum(map(len, words.values())) == 4*(39+9+17+int(tagged)+39*bool(timer))
    if timer:
        reports = bank.front[1, :len(reports)].tolist()
    # Keep the readout cut fixed and allow all outstanding traffic to clear.
    bank.advance()
    assert bank.settled and not (bank.stock[:-1] > 1).any()
    assert all(bank.words(ids[v])[before[ids[v]]:].tobytes().startswith(bytes.fromhex(w))
               for v, w in words.items())
    return [words, reports]


def clocks(width, transfer=False):
    result = []
    for d in range(3):
        for bins in combinations(range(1, 13), 3):
            if transfer:
                result.append([expose(width, d, "flight", bins, timer=mode)
                               for mode in ("after", "odd", "even")])
                continue
            trial = expose(width, d, "flight", bins, timer="before")
            late = (expose(width, d, "flight", bins, timer="after")
                    if bins in TRAINS.values() else None)
            result.append([d, bins, trial, late])
        print("Replayed timing", width, d, flush=True)
    return result


def collect(width):
    data = {}
    for d in range(3):
        data[str(d)] = arms = {}
        for origin in ("flight", "local"):
            arms[origin] = {key: expose(width, d, origin, bins)
                            for key, bins in TRAINS.items()}
        arms["wait"] = {key: expose(width, d, "flight", bins, wait=True)
                        for key, bins in TRAINS.items()}
        for name, pos in (("delay", False), ("page", True)):
            arms[name] = {key: expose(width, d, "flight", TRAINS[key], lag, tagged=pos)
                          for j, key, lag in AMBIGUOUS if j == d}
    data["one"] = expose(width, 0, "flight", TRAINS["two"], (12,))
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--clocks", action="store_true")
    group.add_argument("--transfer", action="store_true")
    opt = parser.parse_args()
    build = clocks if opt.clocks else collect
    if opt.transfer:
        sample = clocks(2, True)
        assert sample == clocks(3, True)
    else:
        sample = build(2)
        assert sample == build(3)
    raw = json.dumps(sample, sort_keys=True, separators=(",", ":")).encode()
    label = "transfer" if opt.transfer else "timed" if opt.clocks else "books"
    file = HERE / f"{label}.json.gz"
    if opt.record:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both collars", sha256(raw).hexdigest())
