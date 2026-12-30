"""Compare regional, joint and shared last-door information using the paired journals."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
F, C = READ["F"], READ["C"]
SITES = F["SITES"]
PROJECTIONS = (lambda x: x[0], lambda x: x[1], lambda x: x)


def calibration():
    reader, rec = F["R"], F["REC"]
    banks = [reader["load"](path) for path in
             (rec.parents[2] / "books.json.gz", rec / "books.json.gz", rec / "cycles.json.gz")]
    reference = None
    for key, panel in banks[0].items():
        moves, routes = reader["transitions"](panel, banks[1][key])
        states, _ = reader["partition"](panel, moves)
        last = reader["chronology"](panel, banks[2][key], moves, routes, states)
        cells = {(d, u): Counter() for d in (0, 1) for u in SITES}
        for opening in states:
            for u in SITES:
                home, door = routes[opening, u][0][-1]
                if home == 33:
                    i, j, k, l = last[moves[opening][u]]
                    assert k == door
                    cells[door, u][3*i+j, l] += 1
        assert reference is None or cells == reference
        reference = cells
    return banks[0]["2026/1"], reference


def weighted(cells, door, weights):
    result = Counter()
    for u, weight in zip(SITES, weights, strict=True):
        for pair, n in cells[door, u].items():
            result[pair] += weight*n
    return result


def marginal(table, project):
    result = Counter()
    for pair, n in table.items():
        result[project(pair)] += n
    return result


def log_coefficients(counts, changes):
    # At fixed total H' = -sum p' log(count). A factor 1/36 applies to the t direction.
    assert sum(changes.values()) == 0
    result = Counter()
    for x, n in counts.items():
        result[n] -= changes[x]
    return {n: c for n, c in result.items() if n > 1 and c}


def entropy(counts):
    n = sum(counts.values())
    return -sum((v/n)*log(v/n) for v in counts.values())


def check_slopes(cells, door):
    base = weighted(cells, door, (1, 1, 1, 1))
    reference_counts = ((3,2,2), (3,2,2), (4,3,3), (1,1,1), (1,1,1),
                        (0,0,0), (0,1,1), (0,1,1), (0,1,1))
    assert tuple(tuple(base[x, y] for y in range(3)) for x in range(9)) == reference_counts
    assert sum(base.values()) == 36 and len(base) == 21
    # X=02 occurs with every Y, and every supported X occurs with some Y.
    # Equality of functions of X and Y at every mark forces both to be constant.
    assert {y for (x, y) in base if x == 2} == {0, 1, 2}
    assert {x for x, _ in base} == set(range(9)) - {5}
    direction = weighted(cells, door, (-3, 9, 1, -7))
    # Per unit K, transfer nine units of marked fraction from 7 to 0.
    # Each donor's conditional table has its own number of marks.
    same_faces = weighted(cells, door, tuple(
        Q(n, cells[door, u].total()) for u, n in zip(SITES, (9, -9, 0, 0), strict=True)
    ))
    expected = ([{7:26, 10:-14, 3:-6, 2:-6}, {}, {2:8, 3:4}],
                [{10:6, 7:-6}, {}, {4:2, 3:2, 2:-4}])
    for variation, coefficients in zip((direction, same_faces), expected, strict=True):
        measured = [log_coefficients(marginal(base, project), marginal(variation, project))
                    for project in PROJECTIONS]
        assert measured == coefficients
    # Signs of I' in both directions, using exact integer inequalities.
    assert 7**26 < 10**14 * 3**10 * 2**14 and 10**6 < 7**6 * 3**2


def check_held(panel, cells):
    warm = len(F["F"]["LAB"]["WARM"])
    for name, weights in F["DRIVES"].items():
        raw = json.loads(gzip.decompress((HERE / f"{name}-books.json.gz").read_bytes()))
        observed = {0: Counter(), 1: Counter()}
        for _, _, (home, door), last in C["read_grants"](panel, raw)[warm:]:
            if home == 33:
                assert last[33] == door
                observed[door][3*last[0]+last[7], last[65]] += 1
        for door, table in observed.items():
            assert table == weighted(cells, door, weights) and len(table) == 21
            inner, outer, joint = (entropy(marginal(table, p)) for p in PROJECTIONS)
            print(name, door, table.total(), "marks, mutual information", f"{inner+outer-joint:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panel, joints = calibration()
    for clock in (0, 1):
        check_slopes(joints, clock)
    check_held(panel, joints)
