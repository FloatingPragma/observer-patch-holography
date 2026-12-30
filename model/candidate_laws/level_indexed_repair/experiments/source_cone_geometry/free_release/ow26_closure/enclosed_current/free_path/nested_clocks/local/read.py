"""Two local decoders for the order of the four endpoints."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["LAB"]["load"]


def receipts(tape):
    return [x >> 3 for x in bytes.fromhex(tape) if x & 7 >= 3]


def one_bit(tape_at_23):
    first = receipts(tape_at_23)[0]
    return 3 if first & 1 else 23


def local_order(home, tape):
    """Given two completed intervals, read the relation from just one book."""
    other, left, right = {3: (23, 8, 16), 23: (3, 2, 4)}[home]
    row = receipts(tape)
    if len(row) < 3:
        raise ValueError("The home interval is incomplete.")
    word = []
    count = 0
    for flags in (row[0], row[2]):
        assert not flags & right or flags & left
        ahead = int(bool(flags & left))+int(bool(flags & right))
        assert ahead >= count
        word.extend([other]*(ahead-count))
        word.append(home)
        count = ahead
    return tuple(word+[other]*(2-count))


def unmarked_order(path):
    out = []
    for u in (3, 23):
        places = [i for i, v in enumerate(path[1:]) if v == u]
        if len(places) < 3:
            return None
        out.extend(((places[0], u), (places[2], u)))
    return tuple(v for i, v in sorted(out))


def read():
    _, roster, sink, _ = BASE["P"]["inputs"]()
    plain = load(HERE.parent / "flights.json.gz")
    marked = load(HERE / "books.json.gz")
    assert len(plain) == 151 and marked.keys() == plain.keys()
    enrolled, other, cases = Counter(), Counter(), Counter()
    for key, pages in plain.items():
        fixed, clocks, both = marked[key]
        for experiment in (fixed, clocks, both):
            assert experiment.keys() == pages.keys()
            for u, word in experiment.items():
                assert bytes(x & 7 for x in bytes.fromhex(word)).hex() == pages[u]
        for u, word in both.items():
            a, b = bytes.fromhex(fixed[u]), bytes.fromhex(clocks[u])
            assert all(x < 16 for x in a) and all(not x & 8 for x in b)
            assert all(x | y == z for x, y, z in zip(a, b, bytes.fromhex(word), strict=True))
        path, _ = BASE["LAB"]["recorded_route"](int(key), pages, roster, sink)
        answer = unmarked_order(path)
        cases[answer] += 1
        if answer:
            for h in (3, 23):
                for run in (clocks, both):
                    assert local_order(h, run[str(h)]) == answer
        if BASE["eligible"](BASE["local"](pages, roster)):
            assert answer and answer[0] == answer[-1]
            for run in (fixed, both):
                assert one_bit(run["23"]) == answer[0]
                assert receipts(run["3"])[0] & 1
                got = [i for i, bits in enumerate(receipts(run["23"]), 1) if bits & 1]
                assert got[0] == (1 if answer[0] == 3 else 3)
            enrolled[answer[0], one_bit(pages["23"])] += 1
        elif answer:
            other[one_bit(fixed["23"]), answer] += 1
    assert enrolled == {(3, 23): 24, (23, 23): 4}
    assert cases == {None: 108, (3, 23, 23, 3): 37, (23, 3, 3, 23): 5, (23, 3, 23, 3): 1}
    assert other == {(3, (3, 23, 23, 3)): 11, (23, (3, 23, 23, 3)): 2,
                     (23, (23, 3, 3, 23)): 1, (23, (23, 3, 23, 3)): 1}
    print("Enrolled outer, silent answer", enrolled)
    print("All endpoint orders", cases)
    print("Other complete intervals", other)
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    read()
