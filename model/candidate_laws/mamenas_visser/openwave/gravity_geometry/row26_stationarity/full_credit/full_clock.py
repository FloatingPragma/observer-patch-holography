"""Reconstruct a convex native clock cell and test a material fixed-volume tangent."""

import argparse
import hashlib
import json
import math
from pathlib import Path

from mpmath import iv
import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull

import run

HERE = Path(__file__).resolve().parent
SHOTS = 2**39
ALPHA = 0.01 / 32768
iv.dps = 55


def self_minus(s):
    return (1 - (s * s + (1 - s) ** 2) / 3) / 2


def cross_minus(s, b):
    return (1 - (s * b + (1 - s) * (1 - b)) / 3) / 2


def range_from_stock(s, b):
    return 1 / (2 * cross_minus(s, b) * (1 - self_minus(s) * self_minus(b)))


def area_volume(ctx, l0, l3, m):
    root = ctx.sqrt
    radius = m / (2 * ctx.sin(ctx.pi / 5))
    base_area = 5 * radius**2 * ctx.sin(2 * ctx.pi / 5) / 2
    alt = root(3) * m / 2
    cap = root(m * m - radius**2)
    area = 5 * root(3) * m * m + 5 * m / 2 * (
        root(l0 * l0 - m * m / 4) + root(l3 * l3 - m * m / 4) - 2 * alt
    )
    volume = 5 * (3 + root(5)) * m**3 / 12 + base_area / 3 * (
        root(l0 * l0 - radius**2) + root(l3 * l3 - radius**2) - 2 * cap
    )
    return area, volume


def ranges(s0, s3, b):
    return range_from_stock(s0, b), range_from_stock(s3, b), range_from_stock(b, b)


def numeric_shape(s0, s3, b):
    return area_volume(math, *ranges(s0, s3, b))


def geometric_mesh(lengths):
    l0, l3, m = lengths
    radius = m / (2 * math.sin(math.pi / 5))
    belt_height = math.sqrt(m * m - 4 * radius**2 * math.sin(math.pi / 10) ** 2)
    upper = {b if a == 0 else a for a, b in run.EDGES if 0 in (a, b)}
    lower = {b if a == 3 else a for a, b in run.EDGES if 3 in (a, b)}
    assert len(upper) == len(lower) == 5 and upper.isdisjoint(lower)
    vectors = np.array(run.law.port_vectors()[0])
    up = vectors[0] / np.linalg.norm(vectors[0])
    points = []
    for i, v in enumerate(vectors):
        if i in (0, 3):
            positive = i == 0
            length = l0 if positive else l3
            height = belt_height / 2 + math.sqrt(length * length - radius**2)
            points.append((1 if positive else -1) * height * up)
        else:
            radial = v - (v @ up) * up
            side = 1 if i in upper else -1
            points.append(
                radius * radial / np.linalg.norm(radial) + side * belt_height / 2 * up
            )
    points = np.array(points)
    for edge in run.EDGES:
        expected = l0 if 0 in edge else l3 if 3 in edge else m
        assert abs(np.linalg.norm(points[edge[0]] - points[edge[1]]) - expected) < 1e-11
    hull = ConvexHull(points)
    edges = {
        tuple(sorted((int(a), int(b))))
        for a, b, c in hull.simplices
        for a, b in ((a, b), (a, c), (b, c))
    }
    assert len(hull.simplices) == 20 and edges == set(run.EDGES)
    return hull.area, hull.volume


def bounds(interval):
    return [
        math.nextafter(float(interval.a), -math.inf),
        math.nextafter(float(interval.b), math.inf),
    ]


def differential():
    s = iv.mpf(1) / 4
    b = iv.mpf(1) / 2
    L, _, M = ranges(s, s, b)
    area, volume = area_volume(iv, L, L, M)
    radius = M / (2 * iv.sin(iv.pi / 5))
    base = 5 * radius**2 * iv.sin(2 * iv.pi / 5) / 2
    area_l = 5 * M * L / (2 * iv.sqrt(L * L - M * M / 4))
    volume_l = base * L / (3 * iv.sqrt(L * L - radius**2))
    x = cross_minus(s, b)
    a = self_minus(s)
    bb = self_minus(b)
    p = x * (1 - a * bb)
    p_s = -(2 * b - 1) / 6 * (1 - a * bb) + x * (2 * s - 1) / 3 * bb
    p_b = -(2 * s - 1) / 6 * (1 - a * bb) + x * a * (2 * b - 1) / 3
    l_s = -p_s / (2 * p**2)
    l_b = -p_b / (2 * p**2)
    scaled_s = (area_l - 2 * area * volume_l / (3 * volume)) * l_s
    eta = -iv.ln(3) / scaled_s
    direction = -l_s / l_b
    assert l_s > 0 and l_b < 0 and eta > 0 and direction > 0
    return {
        name: bounds(q)
        for name, q in dict(
            polar_length=L,
            center_length=M,
            area=area,
            volume=volume,
            area_per_polar_length=area_l,
            volume_per_polar_length=volume_l,
            length_per_pole_population=l_s,
            length_per_belt_population=l_b,
            area_at_uniformly_rescaled_volume_per_pole_population=scaled_s,
            ordinary_restricted_price=eta,
            unscaled_volume_per_belt_population=2 * volume_l * l_b,
            unscaled_volume_belt_compensation=direction,
            unscaled_volume_area_tangent=iv.mpf(0),
            unscaled_volume_entropy_tangent=2 * iv.ln(3),
        ).items()
    }


def entropy(*odds):
    return sum(-s * math.log(s / 3) - (1 - s) * math.log((1 - s) / 3) for s in odds)


def normalized_band(bands, volume0):
    # Remove the common positive scale before interval propagation. A
    # mean-value enclosure preserves the cancellation in the shape derivative.
    u, v = bands[0] / bands[2], bands[1] / bands[2]
    a, V = area_volume(iv, u, v, 1)
    ac, Vc = area_volume(iv, u.mid, v.mid, 1)
    exponent = iv.mpf(2) / 3
    factor = (volume0 / V) ** exponent
    value = ac * (volume0 / Vc) ** exponent
    radius = 1 / (2 * iv.sin(iv.pi / 5))
    base = 5 * radius**2 * iv.sin(2 * iv.pi / 5) / 2
    for q in (u, v):
        da = 5 * q / (2 * iv.sqrt(q**2 - iv.mpf(1) / 4))
        dv = base * q / (3 * iv.sqrt(q**2 - radius**2))
        value += (q - q.mid) * factor * (da - exponent * a * dv / V)
    return value


def certify_continuation():
    # A continuous negative volume derivative inside this entire rectangle
    # and opposite signs on its two b-faces place all four held roots on
    # the unique fixed-volume branch through the measured ordinary stock.
    quarter = iv.mpf(1) / 4
    half = iv.mpf(1) / 2
    _, target = area_volume(iv, *ranges(quarter, quarter, half))
    ds = iv.mpf(1) / 512
    db = iv.mpf(1) / 400
    smin = iv.mpf(7) / 32
    bmin = iv.mpf(12) / 25

    def segment(a, b):
        return iv.mpf([a.a, b.b])

    left_min = math.inf
    right_max = -math.inf
    gradient_min = math.inf
    gradient_max = -math.inf
    shortest = math.inf
    longest = 0.0
    for i in range(32):
        s = segment(smin + i * ds, smin + (i + 1) * ds)
        for j, b in enumerate((bmin, bmin + 18 * db)):
            _, v = area_volume(iv, *ranges(s, s, b))
            bracket = bounds(v - target)
            if j == 0:
                left_min = min(left_min, bracket[0])
            else:
                right_max = max(right_max, bracket[1])
        for j in range(18):
            b = segment(bmin + j * db, bmin + (j + 1) * db)
            L, _, M = ranges(s, s, b)
            a = self_minus(s)
            bb = self_minus(b)
            x = cross_minus(s, b)
            p = x * (1 - a * bb)
            p_b = -(2 * s - 1) / 6 * (1 - a * bb) + x * a * (2 * b - 1) / 3
            l_b = -p_b / (2 * p**2)
            pp = bb * (1 - bb**2)
            m_b = (1 - 3 * bb**2) * (2 * b - 1) / (6 * pp**2)
            radius = M / (2 * iv.sin(iv.pi / 5))
            base = 5 * radius**2 * iv.sin(2 * iv.pi / 5) / 2
            _, volume = area_volume(iv, L, L, M)
            vl = base * L / (3 * iv.sqrt(L**2 - radius**2))
            vm = (3 * volume - 2 * L * vl) / M
            low, high = bounds(2 * vl * l_b + vm * m_b)
            gradient_min = min(gradient_min, low)
            gradient_max = max(gradient_max, high)
            lo, hi = bounds(L / M)
            shortest = min(shortest, lo)
            longest = max(longest, hi)
    assert left_min > 0 and right_max < 0 and gradient_max < 0
    return dict(
        pole_interval=[7 / 32, 9 / 32],
        belt_interval=[0.48, 0.525],
        boxes=32 * 18,
        left_volume_excess_lower=left_min,
        right_volume_excess_upper=right_max,
        volume_belt_derivative=[gradient_min, gradient_max],
        polar_to_middle_length=[shortest, longest],
        minimum_supporting_plane_determinant=certify_convexity(shortest, longest),
    )


def certify_convexity(low_ratio, high_ratio):
    # Normalize the belt edge to one. Every face must have all nine other
    # vertices strictly on its interior side throughout the length enclosure.
    u = iv.mpf([low_ratio, high_ratio])
    r = 1 / (2 * iv.sin(iv.pi / 5))
    h = iv.sqrt(1 - 4 * r * r * iv.sin(iv.pi / 10) ** 2) / 2
    z = h + iv.sqrt(u**2 - r**2)
    points = []
    for i in range(10):
        top = i < 5
        k = 2 * i if top else 2 * (i - 5) + 1
        points.append(
            [r * iv.cos(k * iv.pi / 5), r * iv.sin(k * iv.pi / 5), h if top else -h]
        )
    points.extend([[0, 0, z], [0, 0, -z]])

    def subtract(a, b):
        return [x - y for x, y in zip(a, b, strict=True)]

    def cross(a, b):
        return [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]

    worst = math.inf
    for i in range(5):
        j = (i + 1) % 5
        for a, b, c in (
            (10, i, j),
            (11, 5 + i, 5 + j),
            (i, j, 5 + i),
            (5 + i, 5 + j, j),
        ):
            norm = cross(subtract(points[b], points[a]), subtract(points[c], points[a]))
            origin = -sum(n * x for n, x in zip(norm, points[a], strict=True))
            assert origin > 0 or origin < 0
            for k, point in enumerate(points):
                if k in (a, b, c):
                    continue
                det = sum(
                    n * x for n, x in zip(norm, subtract(point, points[a]), strict=True)
                )
                aligned = det if origin > 0 else -det
                assert aligned > 0
                worst = min(worst, bounds(aligned)[0])
    return worst


def matched_belt(t):
    s = 0.25 + t
    target = numeric_shape(0.25, 0.25, 0.5)[1]

    def drift(b):
        return numeric_shape(s, s, b)[1] - target

    # Track the local branch from b=1/2 by continuation so additional far
    # roots cannot be confused with the implicit curve through equilibrium.
    previous = 0.5
    for step in range(1, 33):
        u = 0.25 + t * step / 32

        def f(b):
            return numeric_shape(u, u, b)[1] - target

        edges = np.linspace(previous - 0.04, previous + 0.04, 161)
        pairs = [
            (x, y)
            for x, y in zip(edges[:-1], edges[1:], strict=True)
            if f(x) * f(y) <= 0 and f(x) > f(y)
        ]
        assert len(pairs) == 1
        previous = brentq(f, *pairs[0], xtol=8e-16)
    assert abs(drift(previous)) < 4e-13
    # Certify at decimal rational sides, with the target independently
    # calculated inside the interval context. The enclosure is much wider
    # than the candidate double root, keeping this validation independent.
    center = math.floor(previous * 10**12)
    lo, hi = (center - 2, center + 3)
    base_iv = area_volume(iv, *ranges(iv.mpf(1) / 4, iv.mpf(1) / 4, iv.mpf(1) / 2))[1]
    s_iv = iv.mpf(1) / 4 + iv.mpf(t)

    def endpoint(j):
        return area_volume(iv, *ranges(s_iv, s_iv, iv.mpf(j) / 10**12))[1] - base_iv

    plus, minus = endpoint(lo), endpoint(hi)
    assert plus > 0 and minus < 0
    return previous, dict(
        denominator=10**12,
        endpoints=[lo, hi],
        volume_residual_brackets=[bounds(plus), bounds(minus)],
    )


def read_clock(rng, sites):
    words = []
    ticks = []
    per_edge = []
    for i, j in run.EDGES:
        s, b = sites[i], sites[j]
        a, bb, x = self_minus(s), self_minus(b), cross_minus(s, b)
        chances = []
        for bits in range(8):
            chances.append(
                math.prod(
                    q if bits & mask else 1 - q for mask, q in ((4, a), (2, bb), (1, x))
                )
            )
        counts = rng.multinomial(SHOTS, chances)
        tick = int(rng.binomial(SHOTS, 0.5))
        active = int(sum(counts[k] for k in (1, 3, 5)))
        r = math.sqrt(math.log(2 / ALPHA) / (2 * SHOTS))
        assert (
            np.max(abs(counts / SHOTS - chances)) <= r and abs(tick / SHOTS - 0.5) <= r
        )
        expected = 1 / (2 * range_from_stock(s, b))
        assert abs(active / SHOTS - expected) <= r
        words.append(counts.tolist())
        ticks.append(tick)
        per_edge.append((active, tick))
    observed = []
    bands = []
    for group in (0, 3, None):
        rows = [
            numbers
            for edge, numbers in zip(run.EDGES, per_edge, strict=True)
            if (group in edge if group is not None else 0 not in edge and 3 not in edge)
        ]
        n = SHOTS * len(rows)
        p, h = np.sum(rows, axis=0) / n
        r = math.sqrt(math.log(2 / ALPHA) / (2 * n))
        observed.append(h / p)
        bands.append(iv.mpf([h - r, h + r]) / iv.mpf([p - r, p + r]))
    return (
        dict(
            sign_words=words,
            independent_ticks=ticks,
            range_estimates=observed,
            range_joint_99=[bounds(q) for q in bands],
        ),
        bands,
    )


def collect():
    design = json.loads((HERE / "full-clock-protocol.json").read_bytes())
    assert (
        design["design_sha256"]
        == hashlib.sha256((HERE / "FULL_CLOCK_DESIGN.md").read_bytes()).hexdigest()
    )
    rng = np.random.default_rng(design["seed"])
    derivative = differential()
    area0, volume0 = numeric_shape(0.25, 0.25, 0.5)
    vref = area_volume(iv, *ranges(iv.mpf(1) / 4, iv.mpf(1) / 4, iv.mpf(1) / 2))[1]
    s0 = entropy(0.25, 0.25, *[0.5] * 10)
    cases = [("ordinary", 0.0, 0.25, 0.25, 0.5, None)]
    for label, (u, v) in dict(
        at0=(1, 0), at3=(0, 1), both=(1, 1), opposed=(1, -1)
    ).items():
        for t in (-1 / 32, 1 / 32):
            cases.append((label, t, 0.25 + t * u, 0.25 + t * v, 0.5, None))
    for t in (-1 / 32, -1 / 64, 1 / 64, 1 / 32):
        b, root = matched_belt(t)
        cases.append(("unscaled_volume", t, 0.25 + t, 0.25 + t, b, root))
    for t in (-1 / 64, 1 / 64):
        cases.append(("belt_only", t, 0.25, 0.25, 0.5 + t, None))
    data = []
    for label, t, s0p, s3, b, root in cases:
        lengths = ranges(s0p, s3, b)
        area, volume = area_volume(math, *lengths)
        h_area, h_volume = geometric_mesh(lengths)
        assert max(abs(h_area - area), abs(h_volume - volume)) < 2e-12
        stocks = [b] * 12
        stocks[0] = s0p
        stocks[3] = s3
        records, bands = read_clock(rng, stocks)
        ca, cv = area_volume(iv, *bands)
        normalized = normalized_band(bands, vref)
        assert (
            area in ca
            and volume in cv
            and area * (volume0 / volume) ** (2 / 3) in normalized
        )
        records.update(
            name=label,
            t=t,
            pole0=s0p,
            pole3=s3,
            belt=b,
            root=root,
            model_ranges=lengths,
            model_area=area,
            model_volume=volume,
            mesh_area=h_area,
            mesh_volume=h_volume,
            model_scaled_area_change=area * (volume0 / volume) ** (2 / 3) - area0,
            model_area_change=area - area0,
            model_volume_change=volume - volume0,
            material_entropy_change=entropy(*stocks) - s0,
            area_joint_99=bounds(ca),
            volume_joint_99=bounds(cv),
            scaled_area_joint_99=bounds(normalized),
        )
        data.append(records)
    secants = {}
    for name in ("at0", "at3", "both", "opposed", "unscaled_volume", "belt_only"):
        for h in sorted(set(abs(z["t"]) for z in data if z["name"] == name)):
            a, z = [
                next(x for x in data if x["name"] == name and x["t"] == v)
                for v in (-h, h)
            ]
            item = {
                k: (z[k] - a[k]) / (2 * h)
                for k in (
                    "model_area_change",
                    "model_scaled_area_change",
                    "material_entropy_change",
                    "model_volume_change",
                )
            }
            low, high = a["scaled_area_joint_99"], z["scaled_area_joint_99"]
            item["scaled_area_joint_99"] = [
                (high[0] - low[1]) / (2 * h),
                (high[1] - low[0]) / (2 * h),
            ]
            secants[f"{name}/{h}"] = item
    return dict(
        design_sha256=design["design_sha256"],
        seed=design["seed"],
        opportunities=SHOTS,
        continuation=certify_continuation(),
        familywise_risk=0.01,
        bonferroni_divisor=32768,
        edges=run.EDGES,
        differential=derivative,
        secants=secants,
        panels=data,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    result = collect()
    encoded = json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
    path = HERE / "full-clock.json"
    if cli.parse_args().write:
        path.write_text(encoded)
    else:
        assert json.loads(encoded) == json.loads(path.read_bytes())
    print("Registered complete-clock derivatives", result["differential"])
    for name, row in result["secants"].items():
        print(name, row)
