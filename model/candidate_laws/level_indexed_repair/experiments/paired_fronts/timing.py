"""One local five-date comparison. No use of sender address in the decoder."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from itertools import combinations, groupby
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE / "motion.py"))
DIRECTIONS = ((1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1))


def five(raw, blocks):
    """First occurrence on each incoming block or each three receipts."""
    word = bytes.fromhex(raw)
    assert word and word[0] % 8 < 3 and word[0] >> 3 == 0
    known = {}
    receipt = turn = 0
    for incoming, items in groupby(word, key=lambda x: x % 8 >= 3):
        if incoming:
            turn += 1
            for byte in items:
                receipt += 1
                for i in range(5):
                    if (byte >> (3+i)) & 1:
                        known.setdefault(i, turn if blocks else (receipt+2)//3)
    return tuple(known.get(i) for i in range(5))


def expected(centre, x, y):
    return tuple(centre+a*x+b*y for a, b in DIRECTIONS)


@lru_cache(None)
def decode(row):
    """Invert every triple. Demand four agreements for the same answer."""
    results = set()
    for i, j, k in combinations(range(5), 3):
        s, t = DIRECTIONS[i]
        a, b = DIRECTIONS[j][0]-s, DIRECTIONS[j][1]-t
        c, d = DIRECTIONS[k][0]-s, DIRECTIONS[k][1]-t
        det = a*d-b*c
        assert det != 0
        if None in (row[i], row[j], row[k]):
            continue
        v, w = row[j]-row[i], row[k]-row[i]
        x, y = Fraction(d*v-b*w, det), Fraction(a*w-c*v, det)
        guess = row[i]-s*x-t*y, x, y
        if sum(l == r for l, r in zip(row, expected(*guess), strict=True)) >= 4:
            results.add(guess)
    assert len(results) <= 1
    return next(iter(results), None)


def mixed(row):
    """Predict Z and the rate from the other four values alone."""
    a, b, _, c, d = row
    if None in (a, b, c, d):
        return None, None
    scale = Fraction(b+d-a-c, 4)
    predicted = Fraction(a+b+c+d, 4)-Fraction(a-c+b-d, 2)
    return scale, predicted


def score(raw, x, y, blocks):
    counts = Counter()
    early, middle, late = (raw[name] for name in ("near", "middle", "far"))
    got = []
    for r, book in enumerate((early, middle, late), 4):
        row = five(book, blocks)
        result = decode(row)
        got.append(result)
        if result is None:
            counts["rejected"] += 1
        elif result != (r, x, y):
            counts["wrong"] += 1
        elif row == expected(r, x, y):
            counts["exact"] += 1
        else:
            counts["corrected"] += 1
        counts["missing"] += row.count(None)
    if None not in got:
        counts["usable"] += 1
        counts["spacing"] += 2*got[1][0]-got[0][0] == got[2][0]
        counts["transfer"] += (got[0][0], got[1][0], got[2][0]) == (4, 5, 6)
    if got[0] is not None:
        r, a, b = got[0]
        counts["held"] += five(raw["held"], blocks)[2] == r+a+b
    single = five(raw["mixed"], blocks)
    rate, prediction = mixed(single)
    counts["rate"] += rate == 1
    counts["predicted"] += prediction is not None and prediction == single[2]
    counts["both"] += rate == 1 and prediction == single[2]
    counts["runs"] += 1
    return counts


def check(key):
    with gzip.open(HERE / f"timing-{key}.json.gz") as f:
        data = json.load(f)
    run, base, _ = M["read"](key)
    for k in ("panel", "law", "options"):
        assert data[k] == base[k]
    points = M["R"]["calibrate"](base)
    totals = [Counter(), Counter()]
    original = [row for row in run["rows"] if not row[0]]
    for (sources, signature, _, trials), (_, initial, fingerprint, tapes) in zip(
            data["rows"], original, strict=True):
        assert (sources, signature) == (initial, fingerprint)
        assert set(trials) == {"near", "middle", "far", "held", "mixed"}
        for i, u in enumerate(data["panel"]):
            raw = {name: tape[i] for name, (_, tape) in trials.items()}
            stripped = bytes(v & 63 for v in bytes.fromhex(raw["near"]))
            assert stripped.hex() == tapes[run["near"].index(u)]
            assert len({bytes(v % 8 for v in bytes.fromhex(book))
                        for book in raw.values()}) == 1
            for clock in (0, 1):
                totals[clock].update(score(raw, *points[u], clock))
    assert all(t["runs"] == 684 for t in totals)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202"):
        for clock, result in zip(("triples", "blocks"), check(case)):
            print(case, clock, result)
