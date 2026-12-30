"""Test fixed signal durations with independent positive weights at each incoming door."""

from collections import defaultdict
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROP = run_path(str(HERE / "propagation.py"))
CHECK = run_path(str(HERE / "check.py"))
BASE = run_path(str(HERE.parent / "read.py"))
HOMES = (35, 18)


def primitive(row):
    divisor = gcd(*row) or 1
    return tuple(x // divisor for x in row)


def inequalities(books, pay, receive):
    # Relative origin, two directed travel times, and six incoming-door weights.
    counts = {}
    for n, home in enumerate(HOMES):
        doors = [0]*6
        credit = 0
        for op in bytes.fromhex(books.get(str(home), "")):
            if op >= 3:
                credit += 1
                doors[3*n + op-3] += 1
                counts[home, credit] = tuple(doors)

    def date(anchor):
        u, i, lag = anchor
        return (int(u == 18), -int(lag == "x"), -int(lag == "y")) + counts[u, i]

    sides = defaultdict(dict)
    result = {}
    for (first, a), (last, b) in PROP["anchor_comparisons"](books, pay, receive):
        phase, *row = (y-x for x, y in zip(date(a), date(b)))
        row = tuple(row)
        if phase == 0:
            result.setdefault(primitive(row), ((first, last),))
        else:
            assert abs(phase) == 1
            sides[phase][row] = (first, last)
    # Compare every lower bound on this trial's relative origin with every upper bound.
    for lo, c1 in sides[1].items():
        for hi, c2 in sides[-1].items():
            result.setdefault(primitive(tuple(x+y for x, y in zip(lo, hi))), (c1,c2))
    return result


def observations():
    stock, _, roster, sink, _ = CHECK["PREP"]["PREP"]["survey"]()
    for dose, path in [(1, HERE.parent / "books.json.gz"), (2, HERE / "books.json.gz")]:
        for name, record in sorted(BASE["records"](path).items()):
            pay, receive = CHECK["tickets"](record, stock, roster, sink)
            yield (dose, name), inequalities(record["books"], pay, receive)


def main():
    first = (-1, -1, 0, -1, -1, 0, 0, 1)
    second = (0, 0, 0, 1, 1, 0, 0, -1)
    wanted = {(1, "18/1"): first, (2, "35/1"): second}
    seen = set()
    for key, rows in observations():
        if key in wanted:
            assert wanted[key] in rows
            seen.add(key)
    assert seen == wanted.keys()
    assert tuple(x+y for x,y in zip(first, second)) == (-1, -1) + (0,)*6
    print("Two records would require a nonpositive summed transit even with tied dates.")
    stock, _, roster, sink, _ = CHECK["PREP"]["PREP"]["survey"]()
    for dose, path, name in [(1, HERE.parent / "books.json.gz", "18/1"),
                             (2, HERE / "books.json.gz", "35/1")]:
        record = BASE["records"](path)[name]
        sent, received = CHECK["tickets"](record, stock, roster, sink)
        def endpoints(u, v, ticket):
            return sent[u, v, ticket][0], received[u, v, ticket][0]
        loc = {u: bytes.fromhex(record["books"][str(u)]) for u in HOMES}
        if dose == 1:
            assert endpoints(18, 35, 2) == (7, 3)
            assert endpoints(35, 18, 2) == (8, 8)
            spans = {35: (3, 7), 18: (6, 8)}
        else:
            assert endpoints(35, 18, 1) == (2, 3)
            assert endpoints(35, 18, 2) == (6, 5)
            spans = {35: (1, 7), 18: (3, 5)}
        for u, (start, stop) in spans.items():
            assert loc[u][start-1] >= 3 and loc[u][stop-1] >= 3
            doors = [code-3 for code in loc[u][start:stop] if code >= 3]
            assert doors == ([1, 2] if u == 35 else [2])
    print("Matching these two elapsed spans transfers the two-leg transit lower bound.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
