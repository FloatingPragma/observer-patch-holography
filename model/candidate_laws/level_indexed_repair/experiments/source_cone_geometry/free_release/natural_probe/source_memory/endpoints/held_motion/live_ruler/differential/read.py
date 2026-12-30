"""Compare vacancy and funded motion using signed ranges and independent leg times."""

from fractions import Fraction as F
from math import asin, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE.parent / "read.py"))
load = LIVE["load"]
ARMS = ("268/0", "268/1", "26/1")
DOSES = (48, 96, 384)


def check_span(q, d, sites, tables, error):
    edges = {
        pair: (
            min(t[pair] for t in tables) * (1 - error) ** 2,
            max(t[pair] for t in tables) * (1 + error) ** 2,
        )
        for pair in tables[0]
    }
    tips = [h for h in sites if h not in (q, d)] + [d]
    matrix = []
    for i, x in enumerate(tips):
        row = []
        radius = 0
        for y in tips:
            a, b, c = edges[q, x], edges[q, y], edges[x, y]
            lo, hi = (
                a if x == y else ((a[0] + b[0] - c[1]) / 2, (a[1] + b[1] - c[0]) / 2)
            )
            row.append((lo + hi) / 2)
            radius += (hi - lo) / 2
        # Every admissible symmetric Gram matrix dominates this one as a
        # quadratic form, by 2|v_i v_j| <= v_i^2 + v_j^2.
        row[i] -= radius
        matrix.append(row)
    while len(matrix) > 1:
        pivot = matrix[0][0]
        assert pivot > 0
        matrix = [
            [
                matrix[i][j] - matrix[i][0] * matrix[j][0] / pivot
                for j in range(1, len(matrix))
            ]
            for i in range(1, len(matrix))
        ]
    # Minimized quadratic form with the source coefficient fixed to one.
    return matrix[0][0], edges[q, d][1]


def check_height_reader():
    for height in (F(0), F(3, 4)):
        pts = [(0, 0, 0), (1, 0, 0), (0, 2, 0), (1, 1, height)]
        table = {
            (i, j): F(sum((x - y) ** 2 for x, y in zip(a, b)))
            for i, a in enumerate(pts)
            for j, b in enumerate(pts)
        }
        measured, _ = check_span(0, 3, range(4), [table], F(0))
        assert measured == height**2


def baseline(ds, d, landmark, path):
    a, b, c = path

    def displacement(h):
        positive = ds[h, landmark] + ds[b, d]
        negative = ds[h, d] + ds[b, landmark]
        return positive - negative

    return displacement(a), displacement(c), ds[d, landmark]


def sign_with_length_error(ds, positive_site, negative_site, d, z, error):
    i, j = positive_site, negative_site
    low = (ds[i, z] + ds[j, d]) * (1 - error) ** 2
    high = (ds[i, d] + ds[j, z]) * (1 + error) ** 2
    assert low > high


def main():
    check_height_reader()
    native = load(HERE.parents[1] / "books.json.gz")["2"]["records"]
    source = load(HERE.parents[3] / "late.json.gz")["2"]
    chart = {int(h): v for h, v in source["chart"].items()}
    d, z, sink = source["target"], source["standardSources"][2], source["sink"]
    earlier = load(HERE.parent / "level-2.json.gz")
    control = load(HERE.parent / "control-2.json.gz")
    books = load(HERE / "survey.json.gz")
    assert (d, z) == (276, 428)
    # Every destination participates in the local complete-door energy bound.
    assert all(
        len(out) == 3
        and h not in out
        and all(v == sink or h in chart[v][0] for v in out)
        for h, (out, _) in chart.items()
    )
    assert len(chart) == 638 and sink not in chart
    reached = {sink}
    while any(h not in reached for h in chart):
        next_homes = {h for h, (out, _) in chart.items() if reached.intersection(out)}
        assert next_homes - reached
        reached |= next_homes
    for q in (258, 440):
        axes = {}
        for dose in DOSES:
            tables = []
            for key in ARMS:
                journal = native[key][str(q)]
                flight, _ = LIVE["LAB"]["flight"](journal["words"], q, chart, sink)
                path = (q, flight[0][2], flight[1][2])
                expected = (281, 258) if q == 258 else (429, 430)
                if key != ARMS[0]:
                    expected = (293, 258) if q == 258 else (419, 440)
                assert path[1:] == expected and any(v == q for _, _, v in flight)
                survey = books[f"{key}/{q}"]
                sites = survey["sites"]
                table = LIVE["table"](survey, sites, chart, sink, dose)
                tables.append(table)
                if dose == 384:
                    continue
                old = earlier[key][str(q)]
                for cut in old["cuts"]:
                    original = LIVE["table"](cut, old["sites"], chart, sink, dose)
                    assert all(table[pair] == val for pair, val in original.items())
                case = control[key][str(q)]
                ds = LIVE["table"](case["cuts"][0], case["sites"], chart, sink, dose)
                axes[dose, key] = baseline(ds, d, z, path)
                if q == 258:
                    assert path[0] == path[2]
                    i, j = path[:2] if key != ARMS[0] else tuple(reversed(path[:2]))
                    sign_with_length_error(ds, i, j, d, z, F(1, 200))
                if q == 440 and dose == 48 and key != "268/1":
                    assert (ds[q, d], ds[q, z], ds[d, z]) == (
                        F(139, 144),
                        F(229, 144),
                        F(199, 144),
                    )
            assert len(tables) == 3 and all(
                t.keys() == tables[0].keys() for t in tables
            )
            lower, source_range_squared = check_span(q, d, sites, tables, F(1, 50))
            assert lower > 0
            height = sqrt(lower)
            angle = degrees(asin(sqrt(lower / source_range_squared)))
            turn = 293 if q == 258 else 419
            chord = 0.98 * sqrt(min(t[q, turn] for t in tables))
            travel = chord + sqrt(chord**2 + 4 * height**2)
            print(q, dose, "funded round trip, minimum path length", travel)
            print(
                q,
                dose,
                "all preparations plus 2% errors, height and angle lower bounds:",
                height,
                angle,
            )
            # Repeating the dose on the other native history can change a distance.
            spread = max(
                sqrt(max(t[p] for t in tables)) - sqrt(min(t[p] for t in tables))
                for p in tables[0]
            )
            assert spread > 0
            print("largest range change across preparations", spread)

        for dose in DOSES[:2]:
            a0, c0, l0 = axes[dose, ARMS[0]]
            for key in ARMS[1:]:
                a1, c1, l1 = axes[dose, key]
                assert a1 == c1
                if q == 258:
                    assert a0 == c0 < 0 < a1
                    # Twice the displacement divided by uv; uv <= 1/4 in
                    # each arm's own one-credit bracket.
                    lower = 4 * (a1 / sqrt(l1) - a0 / sqrt(l0))
                    print(q, dose, key, "positive axial change, lower bound", lower)
                else:
                    assert a1 < 0 < a0 and c0 < 0
                    threshold_squared = (a1 / c0) ** 2 * l0 / l1
                    assert threshold_squared > F(3, 2) ** 2
                    print(
                        q,
                        dose,
                        key,
                        "positive change requires time-product ratio >",
                        sqrt(threshold_squared),
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
