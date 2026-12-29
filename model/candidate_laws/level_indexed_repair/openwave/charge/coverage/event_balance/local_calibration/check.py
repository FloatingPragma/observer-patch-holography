"""Which local electric contrasts would determine the two source values?"""

from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
EVENT = HERE.parent
OUTLETS = tuple(range(32, 38))
FIRST = {0: F(1), 5: F(3, 4), 10: F(-1, 4), 36: F(1, 4)}
SECOND = {1: F(-1, 2), 10: F(1), 16: F(1, 2), 31: F(1, 2)}


def solution(rows, rhs):
    """One exact solution of a rectangular system, with free variables set to zero."""
    width = len(rows[0])
    matrix = [list(map(F, row)) + [F(b)] for row, b in zip(rows, rhs, strict=True)]
    pivots = []
    for column in range(width):
        k = len(pivots)
        pivot = next((i for i in range(k, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        matrix[k] = [v / matrix[k][column] for v in matrix[k]]
        for i, row in enumerate(matrix):
            if i != k and row[column]:
                matrix[i] = [v - row[column] * w for v, w in zip(row, matrix[k], strict=True)]
        pivots.append(column)
    if any(row[-1] for row in matrix[len(pivots):]):
        return None
    answer = [F(0)] * width
    for row, column in zip(matrix, pivots):
        answer[column] = row[-1]
    return tuple(answer)


def dot(row, gains):
    return sum(a * b for a, b in zip(row, gains, strict=True))


def common_price_control(data, near, priority, start, prices, reader):
    """Test all site-independent functions of the three measured task prices."""
    # Each row is the whole local price vector at one possible ready door.
    signatures = sorted({tuple(row) for panel in prices for row in panel})
    assert signatures == [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
    assert sorted(prices[0]) == sorted(prices[1])
    # Every local function of these three cases has a representation by three
    # column weights. In particular this covers nonlinear functions of prices.
    for i in range(3):
        rhs = [int(j == i) for j in range(3)]
        weights = solution(signatures, rhs)
        assert [dot(row, weights) for row in signatures] == rhs

    first, held = [], []
    for col in range(3):
        delta = [a[col] - b[col] for a, b in zip(*prices, strict=True)]
        first.append(sum(weight * delta[u] for u, weight in FIRST.items()))
        held.append(sum(weight * delta[u] for u, weight in SECOND.items()))
    assert first == [F(-3, 4), 0, F(3, 4)] and held == [-2, F(5, 2), F(-1, 2)]
    cross = [a - b for a, b in zip(first, held)]

    six = data["six"]
    doors = list(start)
    assert not six["preparation"]
    cuts, populations = [], []
    exits = []
    for k in range(7):
        if k:
            exits += reader["read_run"](six["pulses"][k - 1]["words"], [0], doors, near, priority)
        if k in (0, 3, 6):
            panel = reader["prices"](six["panels"][k // 3], near, priority)
            assert doors == [p.index(1) for p in panel]
            cuts.append(tuple(map(sum, zip(*panel))))
            populations.append(tuple(doors.count(h) for h in range(3)))
    assert exits == [34, 32, 36, 35, 33, 37]
    assert cuts == [(65, 88, 75), (90, 65, 73), (77, 82, 69)]
    # The first three exits use the even group, the second three the odd group.
    # The source-cycle calibration fixes 14 times the first change plus 13
    # times the second to zero for every conserved stable-gain bank meter.
    restored = [14 * (b - a) + 13 * (c - b) for a, b, c in zip(*cuts)]
    assert restored == [181, -101, -80]
    assert cross == [F(5, 4), F(-5, 2), F(5, 4)]
    # Both null equations are invariant under adding a common column weight.
    # Subtract weight 2 from every weight, then solve the remaining 2x2 system.
    assert sum(cross) == sum(restored) == 0
    assert cross[0] * restored[1] - cross[1] * restored[0] != 0
    assert solution([cross[:2], restored[:2]], [0, 0]) == (0, 0)
    # Independent check in the original three price types. Equal final price
    # histograms at the common catcher give d = 0 for a common local function.
    # The two-window conservation identity then requires each bank change zero.
    assert populations == [(16, 5, 17), (7, 21, 10), (10, 11, 17)]
    changes = [[b - a for a, b in zip(left, right)]
               for left, right in zip(populations, populations[1:])]
    assert changes == [[-9, 16, -7], [3, -10, 7]]
    assert changes[0][0] * changes[1][1] - changes[0][1] * changes[1][0] == 42
    return {"firstPanel": list(map(str, first)), "secondPanel": list(map(str, held)),
            "sixGrantConstraint": restored, "sixGrantPopulations": populations,
            "admissibleLocalFunctions": "constant"}


def audit():
    reader = run_path(str(EVENT / "read.py"))
    start, near, priority = reader["SURVEY"]["survey"]()
    data = json.loads(gzip.decompress((EVENT / "receipts.json.gz").read_bytes()))
    common = data["shared/0"]
    final = []
    final_prices = []
    for source in (0, 1):
        record = data[f"shared/{source}"]
        assert record["preparation"] == common["preparation"]
        assert record["panels"][0] == common["panels"][0]
        doors = list(start)
        reader["read_run"](record["preparation"], [1] * 14, doors, near, priority)
        (pulse,) = record["pulses"]
        assert pulse["words"]["35"] == "fcf8fbf9"
        assert reader["read_run"](pulse["words"], [source], doors, near, priority) == [35]
        prices = reader["prices"](record["panels"][-1], near, priority)
        assert doors == [p.index(1) for p in prices]
        final.append(doors)
        final_prices.append(prices)

    changed = [u for u in range(len(near)) if final[0][u] != final[1][u]]
    assert changed == [0, 1, 5, 10, 15, 16, 27, 31, 36]
    assert [(u, v) for u, row in enumerate(near) for v in row if v >= len(near)] == [
        (u, 40) for u in OUTLETS
    ]
    grounded = [
        [3 * (u == v) - row.count(v) for v in range(len(near))]
        for u, row in enumerate(near)
    ]
    # Columns give the response to a unit gain at one outlet, zero at the other five.
    stocks = []
    for outlet in OUTLETS:
        rhs = [int(u == outlet) for u in range(len(near))]
        column = solution(grounded, rhs)
        assert column is not None and all(dot(row, column) == b for row, b in zip(grounded, rhs))
        stocks.append(column)
    target = tuple(col[0] - col[1] for col in stocks)
    assert target == tuple(F((-1) ** i, 81) for i in range(6))
    contrasts = {}
    for u in changed:
        row = []
        for outlet, col in zip(OUTLETS, stocks, strict=True):
            offsets = [F(0)]
            for v in near[u]:
                payee = col[v] if v < len(near) else int(u == outlet)
                offsets.append(offsets[-1] + col[u] - payee)
            assert offsets.pop() == 0
            row.append(offsets[final[0][u]] - offsets[final[1][u]])
        contrasts[u] = tuple(row)
    assert tuple(map(sum, zip(*contrasts.values()))) == target

    valid = []
    for group in combinations(changed, 4):
        columns = list(zip(*(contrasts[u] for u in group)))
        coefficients = solution(columns, target)
        if coefficients is not None:
            valid.append(dict(zip(group, coefficients, strict=True)))
    assert valid == [FIRST, SECOND]

    # For each triple, exhibit two common-standard meters with identical local
    # readings there: uniform gains, and uniform gains plus a signed perturbation.
    source_zero = tuple(col[0] for col in stocks)
    witnesses = {}
    for group in combinations(changed, 3):
        rows = [source_zero, target, *(contrasts[u] for u in group)]
        rhs = [0, F(1, 2), 0, 0, 0]
        perturbation = solution(rows, rhs)
        assert perturbation is not None
        assert [dot(row, perturbation) for row in rows] == rhs
        witnesses[group] = tuple(1 + x for x in perturbation)

    examples = {}
    for label, gains in (
        ("uniform", (1,) * 6),
        ("alternating", (F(15, 2), -6) * 3),
        ("separately varied", (-7, 0, F(1, 3), 8, 2, -4)),
        ("hidden from 0,5,10", witnesses[0, 5, 10]),
    ):
        observed = {u: dot(row, gains) for u, row in contrasts.items()}
        expected = dot(target, gains)
        assert all(sum(c * observed[u] for u, c in weights.items()) == expected
                   for weights in valid)
        examples[label] = {
            "gains": list(map(str, gains)), "source0Minus1": str(expected),
            "contrasts": {str(u): str(d) for u, d in observed.items()},
        }

    assert [sum(map(abs, table.values())) for table in valid] == [F(9, 4), F(5, 2)]
    return {
        "outlets": OUTLETS, "changed": changed, "indistinguishableTriples": len(witnesses),
        "coefficients": [{str(u): str(c) for u, c in table.items()} for table in valid],
        "examples": examples,
        "measuredPriceControl": common_price_control(data, near, priority, start, final_prices, reader),
    }


def card(results):
    control = results["measuredPriceControl"]
    counts = control["sixGrantPopulations"]
    changes = [
        " / ".join(str(b - a) for a, b in zip(before, after, strict=True))
        for before, after in zip(counts, counts[1:])
    ]
    return {
        "label": "Test every common calibration of local task prices",
        "evidence": "event_balance/local_calibration/README.md",
        "substrate": "On the matched source releases at outlet 35, count which of the three doors each worker can pay first. On the original opening, give source 0 six more grants, clearing after each.",
        "observer": "All 38 workers buy each of their three tasks on separate copies. Outlets 32 to 37 mark which of them pays collector 40.",
        "clock": "Workers count their own funded issues. On the six-grant bank, compare their paid prices before release, after the third clearance and after the sixth.",
        "reading": "Both sources give the same final price distribution at the common catcher. Two changes on the six-grant bank then force every transferable local price calibration to give one constant if it is to conserve charge. Worker-specific electric responses could differ. Four separately calibrated workers would suffice to test the half-unit assignment on this source pair.",
        "values": [
            {"label": "First three grants, change in door populations", "value": changes[0]},
            {"label": "Next three grants, change in door populations", "value": changes[1]},
            {"label": "Common local functions consistent with conservation", "value": control["admissibleLocalFunctions"]},
            {"label": "Four-worker sets determining the source difference", "value": str(len(results["coefficients"]))},
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source comparisons.")
    print(json.dumps(audit(), indent=2))
