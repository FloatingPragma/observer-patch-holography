"""What six repeated legs force for arbitrary prices of one, two or three receipts."""
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

LOOPS = run_path(str(Path(__file__).with_name("loops.py")))
BASE = LOOPS["PATHS"].parent
A, B = 5170, 4720
EQUAL = (3321, 3323, 3508, 3697)
DISTINCT = (3892, 4505)
PAYLOADS = "3eb99cd0cfe07ed11af1c78702eafdf4ad3224e70229922aa073984d95baf7a3"


def positions(p, u):
    return [i for i in range(1, len(p)) if p[i] == u]


def counts(p, i, j):
    mult = Counter(Counter(p[i+1:j+1]).values())
    assert set(mult) <= {1, 2, 3}
    row = tuple(mult[k] for k in (1, 2, 3))
    assert sum(k*n for k, n in enumerate(row, 1)) == j-i
    return row


def turns(p, ids):
    rows = [counts(p, i, j) for i, j in pairwise(ids)]
    if len(ids) >= 6:
        return tuple(map(sum, zip(*rows[2:5], strict=True)))


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i * x * determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i, x in enumerate(rows[0]))


def equal_packets(paths):
    """Reuse the original full packet and signed contact test, both priorities."""
    legs = run_path(str(BASE / "repeat_legs.py"))
    core = run_path(str(BASE / "common_rates.py"))
    sink, links, hand, book = core["N"]["read"]()
    data = legs["archive"]("relay_pair.json.gz", PAYLOADS)
    assert len(data) == 2
    for rev, cases in enumerate(data):
        assert len(cases) == 43 and {h for h, entries in cases} == set(paths)
        at_b = {h: next(row for row in entries if row[0] == B)
                for h, entries in cases}
        assert at_b[3142] == at_b[5873]
        for h, entries in cases:
            legs["repeats"](paths[h], entries, links, sink, hand, book, bool(rev))
    return data


def price_bounds(paths):
    turns_by_h = {}
    shortest = []
    for h, p in paths.items():
        a, b = positions(p, A), positions(p, B)
        shortest.extend(j-i for ids in (a, b) for i, j in pairwise(ids))
        x, y = turns(p, a), turns(p, b)
        if y:
            assert x and a[5]-a[2] == b[5]-b[2]
            turns_by_h[h] = x, y
        # Both endpoints of the allowed overhead interval admit weak
        # translations. Mixing with strictly ordered payment indices suffices.
        for overhead in (-2, 12):
            lo, hi = [], []
            for r, i in enumerate(a):
                for s, j in enumerate(b):
                    limit = j-i+(s-r)*overhead
                    (lo if i > j else hi).append(limit)
            assert not lo or not hi or max(lo) <= min(hi)
    assert min(shortest) == 2
    assert positions(paths[5166], A)[:2] == [8, 40]
    assert positions(paths[5166], B)[:3] == [14, 24, 34]
    assert len(turns_by_h) == 43
    equal_packets({h: paths[h] for h in turns_by_h})
    same = []
    for h in EQUAL:
        x, y = turns_by_h[h]
        assert x == y
        same.append((*x, 1))
    assert determinant(same) == -16
    diffs = []
    for h in DISTINCT:
        x, y = turns_by_h[h]
        diffs.append(tuple(a-b for a, b in zip(x, y, strict=True)))
    assert diffs == [(1, 1, -1), (-4, -1, 2)]
    return len(turns_by_h)


def check():
    raw = decompress(LOOPS["PATHS"].read_bytes())
    assert sha256(raw).hexdigest() == LOOPS["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    assert len(paths) == 520
    n = price_bounds(paths)
    for h, values in ((3142, [68, 210, 232, 284]), (5873, [39, 83, 121, 145])):
        assert positions(paths[h], B)[2:6] == values
        assert h not in EQUAL + DISTINCT
    # After clearing the common denominator the relation is quadratic.
    for d in (-2, 0, 12):
        r, s = Q(142+d, 74+2*d), Q(44+d, 62+2*d)
        assert s*(111-12*r) == 7*r+49
    assert Q(142-2, 74-4) == 2
    return n, Q(142+12, 74+24), Q(44+12, 62+24), Q(44-2, 62-4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Repeated legs, first lower bound and second range", check())
