"""Let a launch depend on the return that prompted it."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "compare.py"))
steps = LAB["steps"]


def launches(trips, last, choice=None):
    seen = {}
    for (k, i, j), p in sorted(trips.items()):
        if i > last or (choice is not None and k != choice):
            continue
        prev = -1 if j == 1 else trips[k, i, j-1][-2]
        seen.setdefault((prev, p), (k, i, j))
    return seen


def counts(prev, p):
    row = steps(p, 2)
    if prev != -1:
        row[p[:2]] -= 1
        if not row[p[:2]]:
            del row[p[:2]]
        row[prev, p[0], p[1]] += 1
    return row


def check():
    trips = LAB["observed"]()
    after = [trips[k, i, j-1][-2:] + p[1:2]
             for (k, i, j), p in trips.items() if j > 1]
    assert (len(after), len(set(after))) == (808, 9)
    lines = (HERE / "relaunch.txt").read_text(encoding="ascii").splitlines()
    spreads = []
    for end, line in zip((47, 48, 75), lines, strict=True):
        rows = [counts(a, p) for a, p in sorted(launches(trips, end))]
        columns = sorted(set().union(*rows))
        spreads.append(LAB["certify_rows"](str(end), rows, columns, [0]*len(rows), line))
    assert spreads == [0, Fraction(112, 5), 42]

    # Each inequality uses just one preparation, with its own turn prices.
    for k in ("02", "2", "donor 1 plus ", "donor 1 plus 0", "donor 1 plus 2", "donor 2 plus "):
        a, b, c, d = (counts(-1 if j == 1 else trips[k, i, j-1][-2], trips[k, i, j])
                      for i, j in ((18, 1), (48, 3), (24, 2), (47, 1)))
        assert [x.total() for x in (a, b, c, d)] == [10, 36, 6, 6]
        assert c+d <= a+b and (a+b-c-d).total() == 34
    return spreads


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
