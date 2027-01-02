"""Four readings at 4300 for a clock that uses only equality of three doors."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turns.py"))
P = T["P"]
RELAY = HERE.parents[1] / "openwave/anchor_test/full_opening/exits/rhythm/second_choice"
PICKS = (3142, 3321, 3508, 4093)
UNIT = (1, 0, 1, 0, 0)


def profiles(p):
    """Five equality patterns. No receipt is attributed to the grant."""
    first = {p[0]: p[1]}
    rows = []
    for u, v, w in zip(p, p[1:], p[2:]):
        f = first.setdefault(v, w)
        if u == w:
            rows.append(0 if u == f else 1)
        elif u == f:
            rows.append(2)
        else:
            rows.append(3 if w == f else 4)
    for v in T["STATIONS"]:
        for n, (i, j) in enumerate(pairwise(P["positions"](p, v)), 1):
            counts = Counter(rows[i-1:j-1])
            assert sum(counts.values()) == j-i
            yield (p[0], v, n), tuple(counts[k] for k in range(5))


def reduced(row):
    # Unit = price[0] + price[2]. Unknowns 0, 1, 2+3, 4.
    a, b, c, d, e = row
    return a-c+d, b, d, e


@lru_cache(maxsize=8192)
def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i * x * det(tuple(r[:i]+r[i+1:] for r in rows[1:]))
               for i, x in enumerate(rows[0]))


def inverse_columns(rows):
    """Cofactor rows are columns of the inverse times its determinant."""
    for i in range(len(rows)):
        others = rows[:i] + rows[i+1:]
        yield tuple((-1)**(i+j)*det(tuple(r[:j]+r[j+1:] for r in others))
                    for j in range(len(rows)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def coefficients(row, matrix):
    return (Q(row[2]-row[3]), *(Q(dot(reduced(row), col), det(matrix))
                                for col in inverse_columns(matrix)))


def best_four(calibration, targets):
    """Exact worst absolute error in denominator units for unit input error."""
    best = None
    valid = tried = 0
    vectors = set(map(reduced, targets))
    for key in combinations(sorted(calibration), 4):
        tried += 1
        matrix = tuple(calibration[h] for h in key)
        d = abs(det(matrix))
        if not d:
            continue
        valid += 1
        columns = list(inverse_columns(matrix))
        worst = 0
        for a, b, c, e in vectors:
            error = sum(abs(a*i+b*j+c*k+e*l) for i, j, k, l in columns)
            if error > worst:
                worst = error
        item = Q(worst, d), key
        if best is None or item < best:
            best = item
    return tried, valid, best


def check():
    raw = decompress(P["LOOPS"]["PATHS"].read_bytes())
    assert sha256(raw).hexdigest() == P["LOOPS"]["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    relay = run_path(str(RELAY / "relay.py"))
    group = relay["packets"](paths, relay["prediction"](paths))
    assert len(group) == 21
    readings = dict(item for p in paths.values() for item in profiles(p))
    targets = set(readings.values())
    assert len(readings) == 3414 and len(targets) == 200
    calibration = {}
    for h in group:
        assert readings[h, 4300, 2] == UNIT
        row = readings[h, 4300, 3]
        assert row[2] == row[3]
        calibration[h] = reduced(row)
    matrix = tuple(calibration[h] for h in PICKS)
    assert abs(det(matrix)) == 3040
    assert [Q(sum(readings[h, 4300, 3]), 2) for h in PICKS] == [66, 172, 15, 48]
    basis = (UNIT, *(readings[h, 4300, 3] for h in PICKS))
    assert det(basis) == -3040
    worst = (12, 3, 29, 29, 21)
    assert worst in targets
    assert sum(map(abs, coefficients(worst, matrix)[1:])) == Q(1053, 190)
    for row in targets:
        factors = coefficients(row, matrix)
        assert tuple(dot(factors, col) for col in zip(*basis)) == row

    # Predict a distinct clock ratio at 4720 outside the calibration group.
    assert 5873 not in group
    p, q, r = (readings[5873, 4720, j] for j in (3, 4, 5))
    assert tuple(1520*x for x in coefficients(p, matrix)) == (0, 682, -295, 1104, 471)
    assert tuple(1520*x for x in coefficients(tuple(map(sum, zip(q, r))), matrix)) == (
        0, -2034, 755, -1728, 1613)
    return best_four(calibration, targets)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Subsets, invertible sets and minimum worst error with releases", check())
