"""Recover source-value equalities from exterior notebooks carrying 0's dates."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from itertools import combinations
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MIXED = run_path(str(HERE.parent / "check.py"))
REPORTERS = (33, 35, 37)


def forecast(word, near, priority, hand, initial, science):
    """Read each matched working receipt and propagate the source's latest actual date."""
    clocks = initial["marks"].copy()
    central = initial["centralCredit"]
    hand = hand.copy()
    pos = Counter()
    dates = {h: [] for h in REPORTERS}
    for origin in word:
        u = origin
        while u < 38:
            sent = science[u][pos[u]]
            assert sent % 8 == hand[u]
            v = near[u][hand[u]]
            hand[u] = (hand[u] + 1) % 3
            pos[u] += 1
            if v < 38:
                got = science[v][pos[v]]
                pos[v] += 1
                assert got % 8 == 3 + priority[v].index(u) and sent // 8 == got // 8
                clocks[v] = max(clocks[v], clocks[u])
                if v == 0:
                    central += 1
                    clocks[0] = central
                if v in dates:
                    dates[v].append(clocks[v])
            u = v
    assert all(pos[u] == len(tape) for u, tape in enumerate(science))
    return dates


def linear_classes(groups):
    """Exact elimination on sums equated by the observed notebook collisions."""
    echelon = {}
    for words in groups.values():
        for w in words[1:]:
            row = list(MIXED["relation"](w, words[0]))
            for col, basis_row in sorted(echelon.items()):
                factor = row[col]
                if factor:
                    pivot = basis_row[col]
                    row = [
                        pivot * a - factor * b
                        for a, b in zip(row, basis_row, strict=True)
                    ]
                    common = gcd(*row)
                    if common > 1:
                        row = [v // common for v in row]
            if any(row):
                echelon[next(j for j, v in enumerate(row) if v)] = row
    free = sorted(set(range(38)) - set(echelon))
    signatures = [[] for _ in range(38)]
    for f in free:
        solution = [Fraction(j == f) for j in range(38)]
        for j, row in sorted(echelon.items(), reverse=True):
            solution[j] = (
                -sum(
                    (a * b for a, b in zip(row[j + 1 :], solution[j + 1 :])),
                    Fraction(0),
                )
                / row[j]
            )
        for j, q in enumerate(solution):
            signatures[j].append(q)
    classes = defaultdict(list)
    for j, signature in enumerate(signatures):
        classes[tuple(signature)].append(j)
    return len(free), list(classes.values()), signatures


def measure():
    data = json.loads(gzip.decompress((HERE / "dates.json.gz").read_bytes()))
    rows = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    base = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )["common"]
    initial_hand, near, priority = MIXED["MODEL"]["survey"]()
    hand = list(initial_hand)
    MIXED["BASE"]["PREVIOUS"]["check_window"](
        base["prep"], base["grants"], near, priority, hand
    )
    groups = defaultdict(lambda: defaultdict(list))
    observations = {}
    for h in REPORTERS:
        run = data[str(h)]
        assert len(run["priorDates"]) == run["startCredit"]
        assert run["priorDates"][-1] == data["initial"]["marks"][h]
        assert len(run["dates"]) == len(rows)
    for i, (word, raw, marks, closing) in enumerate(rows):
        tapes = [bytes.fromhex(t) for t in raw]
        predicted = forecast(word, near, priority, hand, data["initial"], tapes)
        for h in REPORTERS:
            assert predicted[h] == data[str(h)]["dates"][i]
        compact = (
            tuple(tapes[32:]),
            tuple(tuple(j for v, j in marks if v == u) for u in range(32, 38)),
        )
        dates = tuple(tuple(predicted[h]) for h in REPORTERS)
        observations[tuple(word)] = (compact, dates)
        if len(word) <= 2:
            for n in range(4):
                for inds in combinations(range(3), n):
                    groups[tuple(REPORTERS[j] for j in inds)][
                        compact, tuple(dates[j] for j in inds)
                    ].append(tuple(word))
    tables = []
    for panel, outputs in groups.items():
        dim, classes, signatures = linear_classes(outputs)
        tables.append(
            dict(panel=panel, observations=len(outputs), dimension=dim, classes=classes)
        )
    assert [
        r["observations"]
        for r in sorted(tables, key=lambda r: (len(r["panel"]), r["panel"]))
    ] == [191, 193, 240, 237, 242, 239, 271, 273]
    expected_classes = [list(range(32)), *([i] for i in range(32, 38))]
    assert all(r["dimension"] == 7 and r["classes"] == expected_classes for r in tables)
    assert observations[(4, 0)] == observations[(4, 4)]
    assert observations[(1,)] == observations[(4,)]
    original, replacement = observations[(0, 0, 0)], observations[(3, 11, 5)]
    assert original[0] == replacement[0] and original[1][:2] == replacement[1][:2]
    assert original[1][2] == (109, 111) and replacement[1][2] == (109, 112)
    return tables, observations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results, observations = measure()
    print(json.dumps(results, separators=(",", ":")))
    for a, b in [((0,), (1,)), ((4, 0), (4, 4)), ((1,), (4,)), ((0, 0, 0), (3, 11, 5))]:
        x, y = observations[a], observations[b]
        print(a, b, x[0] == y[0], x[1], y[1])
