"""Test optical tetrahedron and cut-area variations using signed paid-outlet records."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import isclose, log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RAY = run_path(str(HERE.parent / "read.py"))


def difference(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def determinant(rows):
    if len(rows) == 2:
        (a, b), (c, d) = rows
        return a*d - b*c
    a, b, c = rows
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            + a[1] * (b[2]*c[0] - b[0]*c[2])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))


def wedge_measure(edges, changes, divisor):
    """Cauchy–Binet and multilinearity; return right-hand speed at a zero volume."""
    norm2 = deriv2 = product = 0.0
    for axes in combinations(range(6), len(edges)):
        block = [tuple(row[j] for j in axes) for row in edges]
        minor = determinant(block)
        slope = 0.0
        for k, row in enumerate(changes):
            substituted = tuple(row[j] for j in axes)
            slope += determinant(block[:k] + [substituted] + block[k+1:])
        norm2 += minor * minor
        deriv2 += slope * slope
        product += minor * slope
    if norm2 < 1e-24:
        return 0.0, sqrt(deriv2) / divisor
    return sqrt(norm2) / divisor, product / (divisor * sqrt(norm2))


def geometry(prob, delta, hellinger=True):
    if hellinger:
        x = [[sqrt(v) for v in row] for row in prob]
        dx = [[d/(2*y) for d, y in zip(row, roots, strict=True)]
              for row, roots in zip(delta, x, strict=True)]
    else:
        x, dx = prob, delta

    def edges(points):
        c, i, j, k = points
        return [difference(row, c) for row in (i, j, k)], [difference(c, i), difference(j, k)]

    tetra, cut = edges(x)
    dtetra, dcut = edges(dx)
    return (*wedge_measure(tetra, dtetra, 6), *wedge_measure(cut, dcut, 4))


def tables(exits, sites):
    channels = [(u, door) for u in sites[1:] for door in (1, 2)]
    return {s: tuple(tuple(int(readings[u] == e) for e in channels) for u in sites)
            for s, readings in exits.items()}


def contract(tabs, weights):
    return tuple(tuple(sum(w * tabs[s][i][j] for s, w in weights.items()) for j in range(6))
                 for i in range(4))


def equal(x, y):
    assert isclose(x, y, abs_tol=2e-11, rel_tol=2e-10), (x, y)


def same_optics(exits, group, order):
    # Exchanges of equal total weight which preserve each donor's *full* six-outlet row.
    collisions = defaultdict(list)
    for a, b in combinations(exits, 2):
        key = tuple(tuple(sorted((exits[a][u], exits[b][u]))) for u in order)
        collisions[key].append((a, b))
    for events in collisions.values():
        for left, right in combinations(events, 2):
            inside = order[1]
            if abs(sum(group[s] == inside for s in left) -
                   sum(group[s] == inside for s in right)) == 1:
                return left, right
    raise AssertionError("no area-preserving, entropy-changing control")


def check_cut(exits, group, panel, inside):
    cycle = panel["doors"]["0"]
    index = cycle.index(inside)
    i, j, k = (cycle[(index+d) % 3] for d in range(3))
    ordered = (0, i, j, k)
    tabs = tables(exits, ordered)
    ref = contract(tabs, dict.fromkeys(tabs, Fraction(1, 54)))
    assert all(3*ref[0][d] == sum(row[d] for row in ref[1:]) for d in range(6))
    ref = [tuple(map(float, row)) for row in ref]
    price = log(1.5)
    gap = 1 - (2+sqrt(7))/(3*sqrt(3))
    separation = (sqrt(7)-1)/3
    baseline_v = sqrt(3)/6 * separation**2 * gap
    baseline_a = separation*sqrt(gap)/2
    # Prior six-step validation in RAY.records established that these last doors were issued.
    keys = {s: (group[s], (s[panel["sites"].index(i)]-1) % 3) for s in tabs}
    counts = Counter(keys.values())
    assert len(counts) == 8
    assert all(n == (9 if g == i else 6) for (g, _), n in counts.items())

    def entropy_slope(weights):
        return -sum(w*log(counts[keys[s]]/54) for s, w in weights.items())

    tests = {
        "balanced": ({i: -1, j: 0.5, k: 0.5}, -0.0231246462382, 0.00776731937785),
        "to J": ({i: -1, j: 1}, -0.00673317299519, 0.00896892786737),
        "to K": ({i: -1, k: 1}, -0.0395161194812, 0.00896892786737),
        "K to J": ({j: 1, k: -1}, 0.0327829464860, 0.00896892786737),
    }
    for label, (group_delta, expected, raw_speed) in tests.items():
        delta = {s: group_delta.get(g, 0)/18 for s, g in group.items()}
        dp = contract(tabs, delta)
        v, dv, area, da = geometry(ref, dp)
        equal(v, baseline_v)
        equal(area, baseline_a)
        equal(dv, 0)
        equal(da, expected)
        equal(entropy_slope(delta), 0 if label == "K to J" else price)
        raw_v, speed, _, _ = geometry(ref, dp, hellinger=False)
        equal(raw_v, 0)
        equal(speed, raw_speed)
        # Independent check of the sign and magnitude with perturbed probability vectors.
        step = 1e-5
        shifted = [[[x + sign*step*d for x, d in zip(row, drow, strict=True)]
                    for row, drow in zip(ref, dp, strict=True)] for sign in (-1, 1)]
        minus, plus = (geometry(p, dp)[2] for p in shifted)
        equal((plus-minus)/(2*step), expected)

    # First-order response on every elementary fresh-setting redistribution.
    scores = {}
    for s, table in tabs.items():
        dp = [difference(row, baseline) for row, baseline in zip(table, ref, strict=True)]
        _, dv, _, da = geometry(ref, dp)
        own = sum(exits[s][u][0] == u for u in (i, j, k))
        scores[s] = (own, dv, da)
    sensitivity = 0.030327250333
    for own, dv, _ in scores.values():
        equal(dv, (own-Fraction(7,3))*sensitivity)
    pairs = [(a, b) for a in tabs for b in tabs
             if group[a] == i and group[b] != i and scores[a][0] == scores[b][0]]
    assert len(pairs) == 264
    slopes = [scores[b][2]-scores[a][2] for a, b in pairs]
    limit = baseline_a*(sqrt(21)-sqrt(3))/(12*gap)
    equal(max(slopes), limit)
    equal(min(slopes), -limit)
    if i == 7:
        for a, b, wanted in [("2100", "0022", -limit), ("2120", "1212", limit),
                             ("2100", "2120", -limit)]:
            a, b = (tuple(map(int, name)) for name in (a, b))
            assert scores[a][0] == scores[b][0]
            equal(scores[b][2]-scores[a][2], wanted)
            equal(entropy_slope({a: -1, b: 1}), price if group[b] != i else 0)
    # A within-group compensator with dV != 0 permits a locally exact constant-V curve
    # tangent to each of the first-order volume-preserving directions above.
    assert {scores[s][0] for s in scores if group[s] == i} == {1, 2, 3}

    left, right = same_optics(exits, group, ordered)
    if i == 7:
        left = ((0,0,0,0), (2,1,0,0))
        right = ((0,1,0,0), (0,2,2,0))
        assert [group[s] for s in left + right] == [65, 7, 65, 65]
    weights = Counter(left)
    weights.subtract(right)
    assert len(weights) == 4 and set(weights.values()) == {-1, 1}
    assert all(x == 0 for row in contract(tabs, weights) for x in row)
    equal(abs(entropy_slope(weights)), price)
    if i == 7:
        tilted = Counter()
        for s in tabs:
            tilted[keys[s]] += Fraction(1,54) + Fraction(weights[s],108)
        before = -sum((m/54)*log(m/54) for m in counts.values())
        after = -sum(float(f)*log(f) for f in tilted.values())
        equal(after-before, -0.00517636313174)


def main():
    survey_dir = RAY["HERE"].parent
    load = RAY["SURVEY"]["load"]
    panels = load(survey_dir.parents[2] / "books.json.gz")
    cases = load(survey_dir / "books.json.gz")
    cycles = load(survey_dir / "cycles.json.gz")
    assert set(panels) == set(cases) == set(cycles) == {"1477/0","1477/1","2026/0","2026/1"}
    for key, panel in panels.items():
        exits, group = RAY["records"](panel, cases[key], cycles[key])
        for inside in panel["sites"][1:]:
            check_cut(exits, group, panel, inside)
        print(key, "all three cuts: 54 elementary derivatives, 264 fixed-volume transfers, exact optical null")
    print("Baseline V=0.009202222023, A=0.089271261013; pooled A'=-0.023124646238")
    print("Pure fixed-volume-tangent crossing transfers reach both signs, +/-0.200197126802")


if __name__ == "__main__":
    main()
