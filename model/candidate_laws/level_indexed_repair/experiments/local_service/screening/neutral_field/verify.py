"""Read the original observer books and the exchanged-source books without a simulator."""

import argparse
from collections import deque
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import contacts  # noqa: E402


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def oriented_contacts(doors):
    """Orient each reciprocal working contact once and every collector door outward."""
    n = len(doors)
    edges = []
    for u, row in enumerate(doors):
        for door, v in enumerate(row):
            if u < v:
                if v != n:
                    assert doors[v].count(u) == row.count(v) == 1
                reverse = doors[v].index(u) if v != n else None
                edges.append((u, door, v, reverse))
    assert 2 * len(edges) - sum(v == n for _, _, v, _ in edges) == 3 * n
    return edges


def routed_current(rows, edges):
    return [
        rows[u][side] - (rows[v][back] if back is not None else 0)
        for u, side, v, back in edges
    ]


def balance(current, edges, n):
    result = [0] * (n + 1)
    for paid, (u, _, v, _) in zip(current, edges):
        result[u] += paid
        result[v] -= paid
    return result


def tree(incidence, start, forbidden=()):
    parent = {start: None}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for v, edge, direction in incidence[u]:
            if v not in parent and edge not in forbidden:
                parent[v] = (u, edge, direction)
                queue.append(v)
    return parent


def path(parent, end):
    result = []
    v = end
    while parent[v] is not None:
        u, edge, direction = parent[v]
        result.append((v, edge, direction))
        v = u
    return result[::-1]


def neutral_test(doors, edges, shots, dose, sources):
    n = len(doors)
    first, second = (routed_current(rows, edges) for rows in shots)
    current = [a - b for a, b in zip(first, second)]
    assert balance(current, edges, n) == [
        dose * (int(u == sources[0]) - int(u == sources[1])) for u in range(n + 1)
    ]
    incidence = [[] for _ in range(n + 1)]
    for i, (u, _, v, _) in enumerate(edges):
        incidence[u].append((v, i, 1))
        incidence[v].append((u, i, -1))
    spanning = tree(incidence, n)
    assert len(spanning) == n + 1
    # With ground value zero, each tree edge reads potential(u) - potential(v).
    potential = {n: 0}
    for v, link in spanning.items():
        if link is not None:
            u, edge, direction = link
            potential[v] = potential[u] - direction * current[edge]
    tree_edges = {entry[1] for entry in spanning.values() if entry is not None}
    periods = {}
    for i, (u, side, v, _) in enumerate(edges):
        if i not in tree_edges:
            periods[f"{u}/{side}/{v}"] = current[i] - (potential[u] - potential[v])
    assert len(periods) == len(edges) - n
    # Two edge-disjoint working routes, chosen by roster order before reading either flow.
    ground_edges = {i for i, (_, _, v, _) in enumerate(edges) if v == n}
    first_path = path(tree(incidence, 2, ground_edges), 3)
    other_path = path(
        tree(incidence, 2, ground_edges | {e for _, e, _ in first_path}), 3
    )
    paths = [
        {
            "stations": [2, *[v for v, _, _ in p]],
            "signedSum": sum(direction * current[e] for _, e, direction in p),
        }
        for p in (first_path, other_path)
    ]
    return current, potential, {"cyclePeriods": periods, "twoWorkingPaths": paths}


def read_opening(seed, forecast=None):
    original = load(HERE.parent / f"books-{seed}.json.gz")
    books = load(HERE / f"books-{seed}.json.gz")
    doors, partners = original["neighbours"], original["receivers"]
    n = len(doors)
    edges = oriented_contacts(doors)
    measured = {}
    doses = {0: 162, 1: 162, 2: 6480, 3: 6480}
    for source, dose in [*doses.items(), (0, 1), (1, 1)]:
        fresh = dose != 162
        book = books[f"{source}/{dose}"] if fresh else None
        words = book["words"] if fresh else original["calibration"][str(source)]
        hands = original["initialHands"].copy()
        rows = contacts(words, doors, partners, hands)
        measured[source, dose] = rows
        if fresh:
            for u, r in enumerate(rows):
                assert (
                    original["openingCredits"][u] + sum(r[3:])
                    == book["closingCredits"][u]
                )
                assert (
                    original["openingDebits"][u] + sum(r[:3])
                    == book["closingDebits"][u]
                )
        if dose > 1:
            assert all(r[0] == r[1] == r[2] for r in rows)
        monopole = routed_current(rows, edges)
        assert balance(monopole, edges, n) == [
            dose * (u == source) for u in range(n)
        ] + [-dose]
    cols = {
        s: [Fraction(r[0], doses[s]) for r in measured[s, doses[s]]] + [Fraction(0)]
        for s in (0, 1)
    }
    long, potential, full = neutral_test(
        doors, edges, [measured[s, 162] for s in (0, 1)], 162, (0, 1)
    )
    assert not any(full["cyclePeriods"].values())
    assert all(potential[u] == 162 * (cols[0][u] - cols[1][u]) for u in range(n + 1))
    expected_path = potential[2] - potential[3]
    assert all(p["signedSum"] == expected_path for p in full["twoWorkingPaths"])
    _, _, exchanged = neutral_test(
        doors, edges, [measured[s, 6480] for s in (2, 3)], 6480, (2, 3)
    )
    assert not any(exchanged["cyclePeriods"].values())
    short, _, single = neutral_test(
        doors, edges, [measured[s, 1] for s in (0, 1)], 1, (0, 1)
    )
    assert any(single["cyclePeriods"].values())
    minimum = sum(Fraction(x, 162) ** 2 for x in long)
    short_norm = sum(x * x for x in short)
    excess = sum((x - Fraction(y, 162)) ** 2 for x, y in zip(short, long))
    assert excess > 0 and short_norm == minimum + excess
    single["squaredCountNorm"] = short_norm
    single["excessAboveUnitSourceMinimum"] = str(excess)
    full["minimumSquaredNormPerSquaredSourceUnit"] = str(minimum)
    targets = [(0, 11), (1, 10)]
    own_forecast = [6480 * (cols[u][2] - cols[u][3]) for u, _ in targets]
    assert all(x.denominator == 1 for x in own_forecast)
    if forecast is None:
        forecast = list(map(int, own_forecast))
    assert own_forecast == forecast
    tasks = []
    for index, (u, v) in enumerate(targets):
        events = []
        for source in (2, 3):
            book = books[f"{source}/6480"]
            count = measured[source, 6480][v][3 + partners[v].index(u)]
            assert count == measured[source, 6480][u][doors[u].index(v)]
            events.append(
                {
                    "grantAt": source,
                    "receiptsFromIssuer": count,
                    "localCreditWindow": [
                        original["openingCredits"][v],
                        book["closingCredits"][v],
                    ],
                }
            )
        observed = events[0]["receiptsFromIssuer"] - events[1]["receiptsFromIssuer"]
        assert observed == forecast[index]
        tasks.append(
            {
                "issuer": u,
                "receiver": v,
                "predictedChange": forecast[index],
                "observedChange": observed,
                "exposures": events,
            }
        )
    assert forecast[0] - forecast[1] == 6480 * Fraction(expected_path, 162)
    answer = {
        "workingStations": n,
        "physicalContacts": len(edges),
        "collectorContacts": [[u, side] for u, side, v, _ in edges if v == n],
        "cycleRank": len(edges) - n,
        "fullTurnNeutral": full,
        "oneUnitNeutral": single,
        "exchangedFullTurnNeutral": exchanged,
        "tasks": tasks,
    }
    return forecast, answer, long, short


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    forecast, first, full1, short1 = read_opening(1879)
    _, second, full2, short2 = read_opening(1901, forecast)
    assert full1 == full2
    changed = sum(x != y for x, y in zip(short1, short2))
    assert changed > 0
    results = {
        "1879": first,
        "1901": second,
        "sameDivergenceOneUnitOpeningsDifferentPhysicalContacts": changed,
    }
    serialized = json.dumps(results, indent=2) + "\n"
    output = HERE / "readings.json"
    if args.record:
        output.write_text(serialized)
    assert output.read_text() == serialized
    print(
        f"Verified all {first['cycleRank']} independent circuits on each bank, both held task changes {forecast} and the one-unit controls."
    )
