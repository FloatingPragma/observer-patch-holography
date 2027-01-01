"""Verify the minimal fixed local test and the six retrieval cases."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
PATHS = R["PATHS"]
T = R["T"]
LABELS = ("0-12", "0-50", "0-71", "44-50", "44-71", "50-71", "44-50-71")


def cases():
    select = {}
    for n in (2, 3):
        for k, w, r, p in T["trials"](n):
            if k in {"A/" + s for s in LABELS}:
                select[k[2:]] = w
            if n == 3 and len(select) == 7:
                break
    for (mode, tag, k), w, r, p in R["trials"](8):
        if k == "0-14-29-31-44-46-50-71" and tag == "A" and mode.startswith("load"):
            select[mode] = w
    for label in (*LABELS, "load106", "load77"):
        w = select[label]
        lo, hi, both = PATHS["lengths"](w)[1]
        assert lo == 6 and hi in (24, 26) and both == lo + hi
        yield w[170][:31], int(hi == 24)


def check():
    rows = list(cases())
    assert len(set(w for w, _ in rows)) == 9
    picks = []
    # These four pairs agree outside four disjoint sets of positions.
    for i, j in ((2, 8), (0, 8), (5, 6), (2, 6)):
        (v, x), (w, y) = rows[i], rows[j]
        assert x != y
        picks.append(
            tuple(k + 1 for k, (s, t) in enumerate(zip(v, w, strict=True)) if s != t)
        )
    assert picks == [(15, 16, 17), (20, 21, 22, 23), (25, 26, 27, 28, 29), (31,)]
    predicates = ((16, (1, 135)), (20, (0, 215)), (29, (1, 215)), (31, (1, 135)))
    six = {}
    for w, short in rows:
        u, v, x, y = (int(w[k - 1] == e) for k, e in predicates)
        assert short == int(u * v or x * y)
        six[u, v, x, y] = short
    table = tuple(
        tuple(six[(*a, y)] for y in (0, 1)) for a in ((0, 1, 0), (0, 1, 1), (1, 1, 1))
    )
    assert table == ((0, 0), (0, 1), (1, 1))
    print("Disjoint supports", picks, "responses", table)
    # The private bit endpoint probabilities and their equal mixture.
    for row, probs in zip(
        table, ((F(0), F(1, 3)), (F(1, 3), F(2, 3)), (F(2, 3), F(1))), strict=True
    ):
        assert max(abs(t - p) for t, p in zip(row, probs, strict=True)) == F(1, 3)
    # Projective X,Z retrieval on the three real qubit preparations.
    # Entries are the numerators of the X,Z components over sqrt(2).
    for row in table:
        args = tuple(1 - 2 * z for z in row)
        assert sum(n * n for n in args) == 2
        assert all(n * (1 - 2 * z) == 1 for n, z in zip(args, row, strict=True))
    # Verify the parallelogram simplification in the qubit upper bound.
    # Both sides have degree at most two in each variable.
    for x, y, t in product((0, 1, 2), repeat=3):
        assert (2 * t) ** 2 + (2 * t - x - y) ** 2 - 2 * (
            (1 - x) ** 2 + (1 - y) ** 2
        ) == 8 * t * t - 4 + 4 * (1 - t) * (x + y) - (x - y) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
