"""Test an independent fifth station against the four-station spatial calibration."""

from fractions import Fraction as Q
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "bearing.py"))
load = B["R"]["LOAD"]


def check_positive(matrix):
    rest = matrix
    while rest:
        pivot = rest[0][0]
        if pivot <= 0:
            return False
        rest = [
            [rest[i][j] - rest[i][0] * rest[0][j] / pivot for j in range(1, len(rest))]
            for i in range(1, len(rest))
        ]
    return True


def rank_four(squared, homes, error):
    centre, *others = homes
    # Every perturbed Gram matrix exceeds G-diag(row error sums)
    # as a quadratic form, by 2|x_i x_j| <= x_i² + x_j².
    gram = []
    factor = (1 + error) ** 2 - 1
    for a in others:
        row = []
        allowance = 0
        for b in others:
            u, v = squared[centre, a], squared[centre, b]
            dist = 0 if a == b else squared[a, b]
            row.append((u + v - dist) / 2)
            allowance += factor * ((u + v + dist) / 2 if a != b else u)
        row[others.index(a)] -= allowance
        gram.append(row)
    return check_positive(gram)


def main():
    base = load(HERE.parents[2] / "books.json.gz")["14"]
    largest_ratio = Q(1)
    within_one = 0
    worst = None
    raw_min, raw_max = {}, {}
    totals = 0
    for gate in (21, 39):
        old = load(HERE.parent / f"ports-{gate}.json.gz")
        new = load(HERE / f"five-{gate}.json.gz")
        assert old.keys() == new.keys() and len(old) == 32
        for key, data in new.items():
            original = old[key]
            y, f, o, p, k = homes = data["members"]
            assert original["members"] == homes[:4]
            assert all(original[name] == data[name] for name in ("issue", "cut"))
            guide, occ, pattern, route = key.split("/")
            assert base["trials"][guide][occ]["clocks"][str(o)] == k
            tables = B["calibrate"](data, homes, base["roster"])

            def identical_on_enrolled(first, expanded):
                return all(expanded[h] == tape for h, tape in first.items())

            assert identical_on_enrolled(original["local"], data["local"])
            assert identical_on_enrolled(original["blank"], data["blank"])
            for dose, columns in original["columns"].items():
                for buyer, tapes in columns.items():
                    assert identical_on_enrolled(tapes, data["columns"][dose][buyer])
            for n, table in tables.items():
                matches = True
                for a, b in combinations(homes[:4], 2):
                    value = table[a, b]
                    target = Q(2, 3) if a == y else Q(1)
                    matches &= (
                        Q(99, 100) ** 2 * value <= target <= Q(101, 100) ** 2 * value
                    )
                    ratio = max(target / value, value / target)
                    if ratio > largest_ratio:
                        largest_ratio = ratio
                        worst = (gate, key, n, a % 1000, b % 1000, value)
                within_one += matches
                assert rank_four(table, homes, Q(1, 100))
                for h in (y, f, o, p):
                    raw_min[h] = min(raw_min.get(h, table[k, h]), table[k, h])
                    raw_max[h] = max(raw_max.get(h, table[k, h]), table[k, h])
                totals += 1
    assert totals == 128
    print(
        "Six work ranges on four stations, all within 1%:",
        within_one,
        "of",
        totals,
        "largest multiplicative length error",
        sqrt(largest_ratio) - 1,
        "at",
        worst,
        "all 128 fifth-station tables require rank four as flat Euclidean distances at 1% tolerance",
    )
    assert within_one == 126
    assert largest_ratio < Q(1011, 1000) ** 2
    print(
        "Fifth-station distance intervals",
        [(h % 1000, sqrt(raw_min[h]), sqrt(raw_max[h])) for h in raw_min],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
