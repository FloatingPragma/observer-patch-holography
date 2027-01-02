"""Withhold one unit at 228, then repeat the 226 job on both native banks."""

from copy import deepcopy
from dataclasses import replace
from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

M = run_path(str(Path(__file__).with_name("mail.py")))
P, law, load, advance = M["P"], M["LAW"], M["load"], M["ADVANCE"]
READERS = (226, 389, 228)
OUT = P["OUT"].with_name("repeat.json.gz")


def audit(bank, before, grants, ref):
    advance(bank, grants)
    assert bank.settled
    books = [bank.words(h)[before[h]:].tobytes().hex() for h in READERS]
    assert books[:2] == ref[1]
    runs = []
    for _ in range(11):
        old = bank.credit + bank.debit
        advance(bank, [226])
        assert bank.settled
        trip = {
            str(h): bank.words(h)[old[h]:].tobytes().hex()
            for h in map(int, np.flatnonzero(bank.credit + bank.debit != old))
        }
        runs.append([[trip.get(str(h), "") for h in READERS], P["digest"](trip)])
    assert runs[0][-1] == ref[-1]
    return books, runs


def acquire():
    sites, _, previous, _, active = P["cases"]()
    source = load(P["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    history = {(k, m): tests for k, m, tests in load(P["OUT"])}
    opening = law["prepare"](202, seed=1522, stock=4, reverse_priority=True)
    warm = law["Settlement"](replace(opening, mask=opening.mask & np.uint8(28))).advance()
    assert warm.settled
    grants = P["boundary"](sites, warm.a.sink)
    assert grants[0] == 228
    homes = sorted({m for _, m in active})
    root = law["reserve"](warm, [0, 3, 9, 4, 6, *homes, *grants * 16, *[226]*11])
    rows = []
    for k, m in sorted(active):
        mask, donor = map(int, k.split("/"))
        bank = deepcopy(root)
        advance(bank, [donor, *(h for j, h in enumerate((9, 4, 6)) if mask & (1 << j))])
        assert bank.settled and M["PAID"](root, bank) == M["cleared"](source[k]["source"])
        base = deepcopy(bank)
        advance(base, [m])
        words = M["PAID"](bank, base)
        assert base.settled and words == M["cleared"](previous[k, m])
        for h in P["SENDERS"]:
            base.mask[h] |= P["label"](h, P["Q"]["first"](sites, words, h))
        before = base.credit + base.debit
        for _ in range(15):
            advance(base, grants)
            assert base.settled
        tests = history[k, m]
        assert tests[0][0] == "send" and tests[-1][0] == "missing"
        yes = audit(deepcopy(base), before, grants, tests[0])
        no = audit(base, before, grants[1:], tests[-1])
        rows.append([k, m, yes, no])
        print("Eleven releases", k, m, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = P["raw"](acquire())
    print("Bytes and digest", len(data), P["sha256"](data).hexdigest(), flush=True)
    if "--record" in sys.argv and not OUT.exists():
        OUT.write_bytes(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())
