"""Read all bilateral flight pages before testing a three-outcome propagation model."""

from collections import Counter, deque
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIR = (
    HERE.parents[2]
    / "experiments/particle_identification/photon/static_response/target_work/paired_releases"
)
ENUM = range(3)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def flight(records, source, stock, hands, doors, payers):
    """Walk the one newly available unit to a vacancy, honouring every local word."""
    stock, hands = stock.copy(), hands.copy()
    pages = {int(u): deque(bytes.fromhex(raw)) for u, raw in records.items()}
    u = source
    assert stock[u] == 1 and max(stock) == 1
    stock[u] += 1
    hits = []
    while stock[u] > 1:
        word = pages[u].popleft()
        assert word == hands[u] and word < 3
        v = doors[u][word]
        assert pages[v].popleft() == 3 + payers[v].index(u)
        if u < 6 and 6 <= v < 12:
            hits.append(v - 6)
        stock[u] -= 1
        stock[v] += 1
        hands[u] = (hands[u] + 1) % 3
        u = v
    assert not any(pages.values()) and max(stock) == 1 and stock[:6] == [1] * 6
    (caught,) = hits
    return caught, stock, hands


def discrepancy(measured, forecast):
    differences = {key: value - forecast[key] for key, value in measured.items()}
    gap = max(abs(v) for v in differences.values())
    return (
        sum(v == 0 for v in differences.values()),
        gap,
        [k for k, v in differences.items() if abs(v) == gap],
    )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = load(PAIR / "books.json.gz")
    after = load(HERE / "continuations.json.gz")
    sites = old["sites"]
    # Some outer neighbours are not visited by this acquisition.
    slot = {v: i for i, v in enumerate(sites)}
    chart = [old["chart"][str(v)] for v in sites]
    doors = [[slot.get(v) for v in c[0]] for c in chart]
    payers = [[slot.get(v) for v in c[1]] for c in chart]
    fixed = [doors[6 + i].index(12 + 2 * i) for i in range(6)] + [
        doors[12 + i].index(6 + i // 2) for i in range(12)
    ]
    cold = [1] * 6 + [0] * 18
    single = Counter()
    shared = Counter()
    used = Counter()
    rewired = 0
    for n, (setting, initial, nexts) in enumerate(
        zip(product(range(3), repeat=6), old["singles"], after, strict=True)
    ):
        assert len(initial) == len(nexts) == 6
        hands = list(setting) + fixed
        starts = [
            flight(data, i, cold, hands, doors, payers)
            for i, data in enumerate(initial)
        ]
        for u, ((stop, deposited, turned), follow) in enumerate(
            zip(starts, nexts, strict=True)
        ):
            i, j = u % 3, stop % 3
            single[i, j] += 1
            for next_source, book in zip((j, j + 3), follow, strict=True):
                fresh = starts[next_source][0] % 3
                actual = (
                    flight(book, next_source, deposited, turned, doors, payers)[0] % 3
                )
                shared[i, j, fresh] += 1
                used[i, j, actual] += 1
                rewired += actual != fresh
    assert n == 728
    unit = 2 * 729
    p = {(i, j): Fraction(single[i, j], unit) for i, j in product(ENUM, repeat=2)}
    assert all(sum(p[i, j] for j in ENUM) == 1 for i in ENUM)
    held = tuple(1 - p[0, j] - p[1, j] for j in ENUM)
    observed = tuple(p[2, j] for j in ENUM)
    products = [p[0, j] * p[1, j] for j in ENUM]
    a, b, c = products
    triangle = 4 * a * b - (c - a - b) ** 2
    assert observed == held and triangle == Fraction(6009488576, 282429536481)
    shift = [Fraction(n, 729) for n in (393, 196, 140)]
    assert all(p[i, j] == shift[(j - i) % 3] for i, j in p)
    assert rewired == 4434
    print("Rows in counts out of", unit, [[single[i, j] for j in ENUM] for i in ENUM])
    print("Held row", held, "observed", observed, "triangle discriminant", triangle)
    forecast = {(i, j, k): p[i, j] * p[j, k] for i, j, k in product(ENUM, repeat=3)}
    same = {t: Fraction(shared[t], unit * 2) for t in forecast}
    continued = {t: Fraction(used[t], unit * 2) for t in forecast}
    assert all(
        sum(D[i, j, k] for k in ENUM) == p[i, j]
        for D in (forecast, same, continued)
        for i, j in p
    )
    for name, D in (("same initial doors", same), ("after first passage", continued)):
        equal, gap, worst = discrepancy(D, forecast)
        print(
            name,
            "exact",
            equal,
            "of 27; largest absolute probability error",
            gap,
            "entries",
            worst,
        )
        t = worst[0]
        print("  example", t, "observed", D[t], "predicted", forecast[t])
    equal, gap, worst = discrepancy(continued, same)
    print(
        "changing doors, exact joint entries",
        equal,
        "of 27; largest change",
        gap,
        "entries",
        worst,
    )
    print("matched individual second arrivals changed tag", rewired, "of", 6 * 729 * 2)
    # A new stage could have a different calibration but must forget the
    # first tag to count as a successful reset.
    for name, matrix in (("shared opening", same), ("continued", continued)):
        choices = []
        for j, k in product(ENUM, repeat=2):
            for i, h in combinations(ENUM, 2):
                if p[i, j] and p[h, j]:
                    left, right = matrix[i, j, k] / p[i, j], matrix[h, j, k] / p[h, j]
                    choices.append((abs(left - right), i, h, j, k, left, right))
        print(name, "largest conditional difference", max(choices))
    assert discrepancy(same, forecast)[:2] == (0, Fraction(8435, 59049))
    assert discrepancy(continued, forecast)[:2] == (0, Fraction(110603, 1062882))
    assert discrepancy(continued, same)[:2] == (0, Fraction(119, 486))
    assert continued[1, 2, 1] / p[1, 2] == Fraction(227, 392)
    assert continued[2, 2, 1] / p[2, 2] == Fraction(301, 786)
    for middle in ENUM:
        rows = [[continued[i, middle, k] / p[i, middle] for k in ENUM] for i in ENUM]
        (a, b, c), (d, e, f), (g, h, j) = rows
        determinant = a * (e * j - f * h) - b * (d * j - f * g) + c * (d * h - e * g)
        assert determinant == Fraction(217171, 43135680)
    print("All three continuing conditional matrices have rank three.")
    return {
        "first_counts_by_input_and_outcome": [
            [single[i, j] for j in ENUM] for i in ENUM
        ],
        "first_releases_per_input": unit,
        "two_stage_trials_per_input": unit * 2,
        "index_order_for_joint_counts": ["input", "intermediate", "final"],
        "same_initial_doors_joint_counts": [
            [[shared[i, j, k] for k in ENUM] for j in ENUM] for i in ENUM
        ],
        "continuing_doors_joint_counts": [
            [[used[i, j, k] for k in ENUM] for j in ENUM] for i in ENUM
        ],
        "matched_individual_second_outcomes_changed": rewired,
    }


if __name__ == "__main__":
    assert main() == json.loads((HERE / "readings.json").read_text())
