"""Reverse the receiving priority and follow the same paid contacts."""
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "flight.py"))
BASE = F["BASE"]
A, B, C, U, V = (F[k] for k in "ABCUV")
Y, Z = (-1, -1), (-2, -1)
CIRCUIT = BASE["PATTERN"]["LAB"]
LAB = CIRCUIT["LAB"]


def measure(desc):
    sys.path.insert(0, str(LAB["HERE"].parents[6]))
    sys.path.insert(0, str(LAB["HERE"].parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration
    mirror = run_path(str(LAB["LAB"]["LAB"]["legacy"] / "mirror_run.py"))
    design = (202, 1, desc, 4, 28)
    refs = (A, C, U)
    pairs, words = LAB["capture"](mirror, registration, design, False, refs)
    again, repeat = LAB["capture"](mirror, registration, design, True, refs)
    assert repeat == words and [m[1] for m in pairs] == [m[1] for m in again]
    _, sites, keep, _, offsets = LAB["panel"](202, 1, False)
    decode = CIRCUIT["BOOK"]["READ"]["READ"]["decode"]
    books = {}
    for x, raw in zip(keep, words, strict=True):
        h = sites[x]
        ops = bytes(op & 7 for op in bytes.fromhex(raw))
        books[x] = tuple(decode(h, offsets[h], desc, ops.hex()))
    marks = [((x, None, pair[1][0]), (B, None, pair[1][1]))
             for x, pair in zip(refs, pairs, strict=True)]
    assert len(books) == 85
    return books, marks


def check():
    for desc in (True, False):
        books, marks = measure(desc)
        assert marks[2][0][2][23:26] == ([24, 27, 27] if desc else [24, 24, 27])
        assert marks[2][1][2][25] == 24
        contacts = BASE["PATTERN"]["contacts"](books)
        assert (24, 26) in contacts[U, B]
        assert (24, 24) in contacts[A, Y]
        if desc:
            assert tuple(books[U][47:52]) == (3, 2, 5, 4, 0)
            chain = ((Y, 24, Z, 23), (Z, 24, B, 25), (B, 27, U, 25),
                     (U, 26, V, 25), (V, 26, A, 27))
        else:
            assert tuple(books[U][47:52]) == (3, 2, 4, 5, 0)
            chain = ((Y, 24, Z, 24), (Z, 24, B, 27), (B, 27, U, 26),
                     (U, 26, V, 26), (V, 26, A, 26))
        for x, i, y, j in chain:
            assert (i, j) in contacts[x, y]
    edges = {(x, i, y, j, 0) for x, i, y, j in BASE["comparisons"](books, marks)}
    periods = dict.fromkeys(books, 120000)
    patterns = {s: (10000,)*12 for s in (A, B, C)}
    for first, second in ((1000, 15000), (15000, 1000)):
        F["witness"](edges, periods, 1, 1, patterns,
                     [(U, 24, U, 25, first), (U, 25, U, 26, second)])
        print("U gaps 24 to 25 and 25 to 26 in units of 1/10000:", first, second)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
