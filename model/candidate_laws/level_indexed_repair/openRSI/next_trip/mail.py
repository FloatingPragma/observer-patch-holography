"""Repeat the post, then release from 226 on the same native bank."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

P = run_path(str(Path(__file__).with_name("post.py")))
R, load, env = P["R"], P["load"], P["ENV"]
LAW = run_path(str(R["CUT"] / "acquire.py"))
ADVANCE = LAW["advance_reserved"]
PAID = LAW["paid_words"]
SHORT = "--short" in sys.argv
N = 4 if SHORT else 16
PREFIX = bytes(w & 231 for w in range(256))


def cleared(words):
    return {h: bytes.fromhex(s).translate(PREFIX).hex() for h, s in words.items()}


def run(base, sites, grants, trip, local, mode):
    bank = deepcopy(base)
    rev = mode in ("reverse", "swap")
    for h in P["SENDERS"]:
        mark = P["label"](h, P["Q"]["first"](sites, local, h))
        if mode == "swap":
            mark = (0, 2, 1, 3)[mark]
        if mode != "silent":
            bank.mask[h] |= mark
    old = base.credit + base.debit
    complete = mode not in ("missing", "707")
    cut = grants.copy()
    cut.remove(707 if mode == "707" else grants[0])
    for turn in range(N):
        pay = cut if not complete and turn == N - 1 else grants
        ADVANCE(bank, pay, reverse=rev)
        assert bank.settled
        if complete or turn < N - 1:
            assert np.array_equal(bank.hand, base.hand)
            assert np.array_equal(bank.stock[:-1], base.stock[:-1])
            assert bank.stock[-1] - base.stock[-1] == len(grants) * (turn + 1)
            assert np.all(
                bank.debit[bank.a.active] - base.debit[bank.a.active] == 3 * (turn + 1)
            )
    books = [bank.words(h)[old[h] :].tobytes().hex() for h in P["READERS"]]
    changed = int(np.count_nonzero(bank.hand != base.hand))
    old = bank.credit + bank.debit
    ADVANCE(bank, [226], reverse=rev)
    assert bank.settled
    actual = {
        str(h): bank.words(h)[old[h] :].tobytes().hex()
        for h in map(int, np.flatnonzero(bank.credit + bank.debit != old))
    }
    if complete:
        assert P["routes"](actual) == P["routes"](trip)
    return [mode, books, changed, P["digest"](actual)]


def acquire():
    sites, _, previous, _, ambiguous = P["cases"]()
    source = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
    trips = load(env / "flight/trips.json.gz")
    opening = LAW["prepare"](202, seed=1522, stock=4, reverse_priority=True)
    warm = LAW["Settlement"](
        replace(opening, mask=opening.mask & np.uint8(28))
    ).advance()
    assert warm.settled
    prior = load(env.parent / "prior-1522.json.gz")
    assert R["PRE"]["ledger"](warm) == cleared(prior)
    grants = P["boundary"](sites, warm.a.sink)
    homes = sorted({m for _, m in previous})
    reserved = LAW["reserve"](warm, [0, 3, 9, 4, 6, *homes, *grants * N, 226])
    rows = []
    for key in sorted(trips):
        mask, donor = map(int, key.split("/"))
        bank = deepcopy(reserved)
        ADVANCE(bank, [donor, *(h for j, h in enumerate((9, 4, 6)) if mask & (1 << j))])
        assert bank.settled and PAID(warm, bank) == cleared(source[key]["source"])
        for m in homes:
            if SHORT and (key, m) not in ambiguous:
                continue
            base = deepcopy(bank)
            ADVANCE(base, [m])
            assert base.settled and not (base.mask & 3).any()
            local = PAID(bank, base)
            assert local == cleared(previous[key, m])
            ctrl = (key, m) in ambiguous
            modes = (
                ("send", "reverse", "swap", "silent", "missing") if ctrl else ("send",)
            )
            if SHORT:
                modes = ("send", "707")
            tests = [
                run(base, sites, grants, trips[key][str(m)]["226"], local, mode)
                for mode in modes
            ]
            rows.append([key, m, tests])
        print("Completed", key, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    out = P["OUT"].with_name("post4.json.gz") if SHORT else P["OUT"]
    data = P["raw"](acquire())
    print("Bytes and digest", len(data), P["sha256"](data).hexdigest(), flush=True)
    if "--record" in sys.argv and not out.exists():
        out.write_bytes(compress(data, mtime=0))
    assert data == decompress(out.read_bytes())
