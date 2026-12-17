"""Predict rail reports from the main reverse calibrations and three field taps."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import exp

import sympy as s

from .registration import HERE, digest

CAL = (0, 1, 2, 3, 5, 6)
PILOTS = (0, 1, 2, 4, 5)
LABELS = "GABCDEHJKLF"


def features(a, u):
    # u=b+d. On this alphabet only one of b,d needs to be inspected given a.
    depth = int(abs(a - u) == 2)
    step = min(4, max(0, a)) + (u + 2) // 3
    d = u - 2 if a >= 3 else 0
    b = u - d
    k = step - u
    n = int(a == 5) - int(u == 4)
    return step, depth, (1, a, b, k, d, n)


def adaptive(row):
    a = row[0]
    if a in (-1, 2, 5):
        u = {-1: 1, 2: 2, 5: 3}[a]
    elif a in (0, 1):
        u = row[1]
    elif a in (3, 4):
        u = 2 + row[3]
    else:
        raise ValueError("outside the registered alphabet")
    return features(a, u)


def targets(edges):
    # Material decoding is supplied. The first six links specify its longitudinal arm.
    targets = [(0, 0)]
    for j, (a, b, p, q, _) in enumerate(edges):
        assert b == j + 1
        is_arm = int(p not in (2, 3))
        assert is_arm == int(q not in (0, 1)) and targets[a][1] == 0
        targets.append((targets[a][0] + 1 - is_arm, is_arm))
    return targets


def positions(inputs, reg):
    codes = []
    for h in "PQ":
        rows = inputs["forecasts"][h]
        by_id = dict(
            zip(
                inputs["names"].values(),
                rows["first_seven"] + rows["held_four"],
                strict=True,
            )
        )
        assert [inputs["names"][x] for x in LABELS] == reg["guide"]
        matrix = []
        sign = 1 if h == "P" else -1
        for uid in reg["guide"]:
            a, b, k, d = by_id[uid][:4]
            assert all(z % 2 == 0 for z in (b, k, d))
            matrix.append([a, sign * b // 2, sign * k // 2, sign * d // 2])
        codes.append(matrix)
    assert codes[0] == codes[1]
    sizes = {}
    for n in range(1, 5):
        for js in combinations(range(4), n):
            sizes["".join(map(str, js))] = len(
                {tuple(c[i] for i in js) for c in codes[0]}
            )
    assert [k for k, v in sizes.items() if v == 11] == ["013", "0123"]
    result = [adaptive(c) for c in codes[0]]
    material = targets(reg["edges"])
    assert [(z, q) for z, q, _ in result] == material
    for code, decoded in zip(codes[0], result, strict=True):
        assert decoded == features(code[0], code[1] + code[3])
        assert list(decoded[2][1:5]) == code
    X = s.Matrix([row for _, _, row in result])
    # The space of exterior readings is harmonic at A,B,C,D,E.
    stars = s.zeros(5, 11)
    for i, j, *_ in reg["edges"]:
        for a, b in ((i, j), (j, i)):
            if 1 <= a <= 5:
                stars[a - 1, b] += 1
                stars[a - 1, a] -= 1
    assert stars.rank() == 5 and stars * X == s.zeros(5, 6)
    return sizes, material, X


def compare_heights(panel, reg, material):
    # Work directly with the conditional signed trits. The comparison
    # target uses unit steps, c=1/sqrt(5), phi=(1+sqrt(5))/2.
    small = F(4472135954999579, 10**16)
    large = small + F(1, 10**16)
    assert 5 * small**2 < 1 < 5 * large**2
    means = []
    minimum = reg["shots"]
    for row in panel["trits"]:
        signs = []
        for miss, pos, neg, other in row:
            m = pos + neg + other
            assert miss + m == reg["shots"]
            minimum = min(minimum, m)
            signs.append(F(pos - neg, m))
        assert len(signs) == 12
        means.append(signs)
    # Edge increments point along one of two core or two branch bearings.
    # Equal increments give 1, core/core gives c, branch/branch gives
    # -c across the two different types. Core/branch gives signed c.
    directions = []
    for i, j, *_ in reg["edges"]:
        t, z = material[j]
        directions.append((z, 2 * (t % 2) - 1))
    residual = F(0)
    for i, (z, g) in enumerate(directions):
        for j, (w, h) in enumerate(directions):
            dot = sum(a * b for a, b in zip(means[i], means[j], strict=True)) / 4
            if (z, g) == (w, h):
                gap = abs(dot - 1)
            else:
                sign = 1 if (z == w == 0 or g == h) else -1
                gap = max(abs(dot - sign * c) for c in (small, large))
            residual = max(residual, gap)
    eps = F(26, 10000)
    risk = 480 * exp(-minimum * float(eps) ** 2 / 2)
    assert risk < 0.000154 and residual < F(47, 100000)
    eta = F(162, 10000)
    assert residual + 6 * eps < eta
    # Cross Schur complement perturbation using a measured projection
    # on the left and a target projection on the right.
    norm = 1 + 2 * (large + eta) / (1 - large - 2 * eta)
    norm0 = 1 + 2 * large / (1 - large)
    lo = (1 - large) / 2 - eta * norm * norm0
    hi = (1 - small) / 2 + eta * norm * norm0
    assert F(15, 100) < lo < hi < F(40, 100)
    return {
        "minimum_detected": minimum,
        "max_dot_discrepancy_upper_millionths": int(residual * 10**6) + 1,
        "simultaneous_risk_bound_both_panels": 0.000154,
        "normal_dot_outward_milli": [int(lo * 1000), int(hi * 1000) + 1],
    }


def predict(X, core_pilots):
    # Harmonicity at C makes CD identical to BC at every write.
    H = X[list(CAL), :]
    assert H.det() == 1
    path = s.Matrix([[-int(j < i) for j in range(6)] for i in CAL])
    path[:, 2] += path[:, 3]
    W = X * H.inv() * path[:, list(PILOTS)]
    assert W.rank() == 5
    assert W.applyfunc(int) == W
    cumulative = s.Matrix([[1, 1, 1], [0, 1, 1], [0, 0, 1]])
    forecast = W * s.Matrix(core_pilots).T * cumulative
    # Each pilot and each forward report was rounded once, to the nearest bin.
    twice_error = s.Matrix(
        [[(t + 1) * sum(map(abs, W[i, :])) + 1 for t in range(3)] for i in range(11)]
    )
    return forecast, twice_error, W


def rows(M):
    return [[int(a) for a in r] for r in M.tolist()]


def scores(panel, X, reg):
    forecast, error, W = predict(X, [[r[j] for j in PILOTS] for r in panel["pilot"]])
    y = s.Matrix(panel["held"])
    assert all(2 * abs(a) <= b for a, b in zip(forecast - y, error, strict=True))
    # The instrument comparison uses the unrounded transfer interval.
    t = 2
    margin = min(
        2 * abs(forecast[i, t] - forecast[j, t]) - error[i, t] - error[j, t]
        for i, j in combinations(range(11), 2)
    )
    assert margin > 0
    visits = []
    for trial in panel["trials"]:
        counts = [0] * 11
        for reading, n in trial:
            hit = [
                i for i in range(11) if 2 * abs(reading - forecast[i, t]) <= error[i, t]
            ]
            assert len(hit) == 1
            counts[hit[0]] += n
        assert sum(counts) == reg["shots"]
        visits.append(counts)
    assert len(visits) == reg["stops"]
    assert all(sum(col) > 0 for col in zip(*visits, strict=True))
    # Separate check of the low-denominator formulas using only central rows for fitting.
    scale = (18, 162, 1458)
    micro = reg["den"]
    fit = s.Matrix(
        [
            [round(F(int(forecast[i, j]) * scale[j], micro)) for j in range(3)]
            for i in CAL
        ]
    )
    coef = X[list(CAL), :].inv() * fit
    scaled = X * coef
    assert all(
        2 * abs(micro * scaled[i, j] - scale[j] * y[i, j]) <= scale[j]
        for i in range(11)
        for j in range(3)
    )
    # Lose the last main seam pilot. The H placement would merge with E.
    assert W[6, :] - W[5, :] == s.Matrix([[0, 0, 0, 0, -1]])
    control = forecast.copy()
    control[6, :] = forecast[5, :]
    assert 2 * abs(control[6, t] - y[6, t]) > error[6, t]
    return {
        "tap": panel["tap"],
        "prediction": rows(forecast),
        "max_discrepancy_bins": int(max(map(abs, forecast - y))),
        "max_allowed_bins": str(F(int(max(error)), 2)),
        "interval_gap_bins": str(F(int(margin), 2)),
        "distinct_by_write": [len(set(y[:, i])) for i in range(3)],
        "blind_counts": visits,
        "scaled_coefficients": rows(coef),
        "wrong_H_gap_bins": int(abs(control[6, t] - y[6, t])),
    }


def make():
    files = [HERE / "eleven_chart.json", HERE / "rail_signals.json"]
    prior, rail = [json.loads(p.read_bytes()) for p in files]
    source = prior["source"]
    assert source["inputs"]["strand_chart.json"] == rail["chart"]
    assert all(
        rail[k] == source[k] for k in ("release", "seed", "run", "manifest_sha256")
    )
    sizes, material, X = positions(prior, rail)
    panels = {h: scores(row, X, rail) for h, row in rail["panels"].items()}
    for h, panel in panels.items():
        panel["height_comparison"] = compare_heights(rail["panels"][h], rail, material)
    return {
        "source": source,
        "inputs": {p.name: digest(p) for p in files},
        "guide": rail["guide"],
        "names": LABELS,
        "scope": "2a to 2b. Matched static preparations and rounded terminal reports. Material geometry supplied. No elapsed time inferred.",
        "distinct_fixed_subsets": sizes,
        "step_and_depth": material,
        "features": rows(X),
        "calibration_names": "".join(LABELS[i] for i in CAL),
        "calibration_links": ["GA", "AB", "BC", "DE", "EH"],
        "den": rail["den"],
        "shots": rail["shots"],
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
