"""Identify the six delays or vacancy by comparing unmarked T and U prefixes."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "far_read.py"))
T, U, D, adj, L = (F[k] for k in ("T", "U", "D", "adj", "L"))
DIGEST = "1340dbfcb33f8e36ef66c374520236ac9008c960d7741bebd25d61422107f0a8"


def joint(tape, y_slot, parity):
    """T sees only its prefix and one bit from U. No guide marks."""
    assert y_slot in (3, 5) and parity in (0, 1)
    assert tape.count(2) == 1 and tape[-1] == 2  # First payment to Y.
    assert tape.count(0) == tape.count(1) == 1
    if y_slot not in tape:
        return -1
    pos = tape.index(y_slot)
    if pos > tape.index(1):
        return 5
    if pos < tape.index(0):
        assert tape.index(0) in (2, 3)
        return tape.index(0)-2
    assert tape.index(1) in (4, 5)
    if tape.index(1) == 5:
        return 4
    return 3-parity


def compare(t, u, flip):
    prefix = t[:t.index(2)+1]
    bit = u[:u.index(5)].count(4) % 2
    return joint(prefix, 3 if flip else 5, bit)


def load():
    raw = gzip.decompress((HERE / "joint.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert set(data) == {"1", "-1"}
    return data


def incoming(books):
    # The reference clock comparison used only these unmarked prefixes.
    left = {u: w for u, w in books.items() if u not in (T, U, D)}
    chart = {u: (adj(u), sorted(adj(u), reverse=True)) for u in left}
    return F["upstream"](chart, left)


def witnesses(group, budget, flip):
    def pair(panel, station):
        runs = group[panel]["trials"]
        return [L["decode"](runs[f"{budget}/{i}/plain/{flip}"])[station] for i in (0, 1)]

    short, medium = pair("0/0", U)
    assert short == medium
    left, right = pair("1/1", T)
    assert left == right
    odd, even = pair("1/1", U)
    assert [w[:w.index(5)].count(4) for w in (odd, even)] == [9, 10]
    assert compare(left, odd, flip) == 2 and compare(right, even, flip) == 3


def check():
    discovery = F["load"]("second")
    totals = Counter()
    for sense, case in load().items():
        old = discovery[sense]
        assert case["source"] == old["source"] and case["original"] == old["original"]
        group = case["panels"]
        assert set(group) == {"0/0", "0/1", "1/0", "1/1"}
        for panel, row in group.items():
            first, last = map(int, panel.split("/"))
            assert row["setup"] == old["panels"][panel]["setup"]
            opening = row["setup"]["opening"]
            assert len(row["trials"]) == 24
            for n, i, mode, flip in product((24, 33), range(3), ("plain", "vacant"), (0, 1)):
                raw = row["trials"][f"{n}/{i}/{mode}/{flip}"]
                books, _ = F["audit"](opening, i, mode, raw, budget=n, reverse_t=flip)
                assert all(op < 6 for w in books.values() for op in w)
                # The matched event is the first issue on T to U. The reader
                # does not receive a setup, budget, later payment or mark.
                value = compare(books[T], books[U], flip)
                totals[value] += 1
                if mode == "vacant":
                    assert value == -1
                    assert F["GUIDE"][2] not in books
                    continue
                route, prefix = incoming(books)
                assert value == first+last+(0, 1, 3)[i]
                assert len(route)-1 == 10+2*value
                prior = old["panels"][panel]["trials"][str(i)]["plain"]["books"]
                assert (route, prefix) == incoming(L["decode"](prior))
        for budget, flip in product((24, 33), (0, 1)):
            witnesses(group, budget, flip)
    assert totals == {-1: 96, 0: 8, 1: 24, 2: 24, 3: 16, 4: 16, 5: 8}
    print("T and one bit from U: six travel classes and vacancy, 192/192 comparisons.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
