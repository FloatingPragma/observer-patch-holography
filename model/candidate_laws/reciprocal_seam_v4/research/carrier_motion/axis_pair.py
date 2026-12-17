"""Two recorded tracks, from marker matches and signed comparisons only."""

import json
from itertools import combinations, pairwise, product
from math import log, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from mpmath.ctx_iv import MPIntervalContext

HERE = Path(__file__).parent
MANIFEST = "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
# Identity keys shared with the existing monitored report. No sorting by address.
MARK = {"D": 290, "B": 288, "E": 153, "A": 152, "C": 291}
SCALE = 3 / sin(2 * pi / 5) ** 2
RISK = 0.005
RATE_ERROR = 1e-10
IV = MPIntervalContext()
IV.dps = 35


def read(name):
    return json.loads((HERE / f"{name}.json").read_text())


def bounds(x):
    return [np.nextafter(float(x.a), -np.inf), np.nextafter(float(x.b), np.inf)]


def heard(a, b, rates):
    key = f"{a}>{b}"
    table = rates[key if key in rates else f"{b}>{a}"]["rates"]
    value = 0
    for pair in table:
        row = []
        for outcome in pair:
            p, u, v = [IV.mpf(z) + IV.mpf([-RATE_ERROR, RATE_ERROR]) for z in outcome]
            if p.a <= 0:
                raise ValueError("unresolved arrival")
            row.append((u - v) / p)
        value += (row[0] - row[1]) / 2
    return value


def tracks(labels):
    c, l = zip(*labels, strict=True)
    if len(set(c + l)) != 5 or c[:3] != l[1:]:
        raise ValueError("need three matched markers and two distinct tips")
    return c, l


def frame(labels, rates, side):
    c, l = tracks(labels)
    pairs = {frozenset(pair) for row in (c, l) for pair in combinations(row, 2)}
    assert len(pairs) == 9
    q = {pair: heard(*(MARK[i] for i in pair), rates) ** 2 for pair in pairs}
    a, b, k, d = c
    e = l[0]

    def r(i, j):
        return q[frozenset((i, j))]

    s = IV.sqrt(r(a, b))

    def x(i):
        return (r(a, b) + r(a, i) - r(b, i)) / (2 * s)

    f = x(k)
    g = IV.sqrt(r(a, k) - f**2)

    def tip(i, sign):
        xx = x(i)
        y = (r(a, k) + r(a, i) - r(k, i) - 2 * f * xx) / (2 * g)
        h2 = r(a, i) - xx**2 - y**2
        if h2.a <= 0:
            raise ValueError("unresolved side")
        return xx, y, sign * IV.sqrt(h2)

    z = IV.mpf(0)
    return {a: (z, z, z), b: (s, z, z), k: (f, g, z), d: tip(d, 1), e: tip(e, side)}


def step(f, i, j):
    return [b - a for a, b in zip(f[i], f[j], strict=True)]


def geometry(f, labels, times):
    c, l = tracks(labels)
    d, e = c[-1], l[0]
    velocity = []
    for path in (c, l):
        velocity.append(
            [
                [bounds(a / int(dt)) for a in step(f, i, j)]
                for i, j, dt in zip(path[:-1], path[1:], np.diff(times), strict=True)
            ]
        )
    return {
        "position": {i: list(map(bounds, p)) for i, p in f.items()},
        "velocity_per_write_colour_lower": velocity,
        "held_square": bounds(sum(v**2 for v in step(f, d, e))),
        "closure": list(
            map(
                bounds,
                [
                    p - q
                    for p, q in zip(step(f, l[1], e), step(f, c[1], d), strict=True)
                ],
            )
        ),
    }


def coefficients(f, labels):
    """Express the negative first lower step in the colour step basis."""
    c, l = tracks(labels)
    u, v, w = [step(f, i, j) for i, j in pairwise(c)]
    x, y, z = f[l[0]]
    wc = z / w[2]
    vc = (y - wc * w[1]) / v[1]
    uc = (x - wc * w[0] - vc * v[0]) / u[0]
    return uc, vc, wc


def orientation(raw, owner, labels):
    c, l = tracks(labels)
    arcs = list(map(tuple, raw["arcs"]))
    tree = nx.Graph(arcs)
    index = {a: i for i, a in enumerate(arcs)}
    t = raw["teams"][str(owner)]
    # Query the marker routes. Check that they share no sampled links.
    ids = [MARK[i] for i in (*c, l[0])]
    routes = [nx.shortest_path(tree, i, j) for i, j in pairwise(ids)]
    if (
        any(len(p) != 2 for p in routes)
        or len(set(ids)) != 5
        or nx.shortest_path(tree, ids[0], ids[-1]) != ids
        or any(tuple(reversed(p)) not in index for p in routes)
    ):
        raise ValueError("different marker routing")
    selected = [[index[tuple(p)], index[tuple(reversed(p))]] for p in routes]
    shots = np.array(t["outcomes"])[selected]
    n = 2**20
    assert np.all(shots.sum(axis=-1) == n)
    u = shots[..., 2] - shots[..., 0]
    primitive = u[:, 0] - u[:, 1]
    measured = SCALE * primitive / (2 * n)
    factor = log(2 * 24 / RISK)
    radius = SCALE * (sqrt(factor / (2 * n)) + 2 * factor / (3 * n))
    assert radius < 0.007
    # All four two-ended means are independent. A determinant is
    # separately affine in each entry, even after the last two rows add.
    multiplier = SCALE / (2 * n)
    pad = 4430
    assert multiplier * pad > 0.007
    box = primitive + pad * np.array(
        list(product((-1, 1), repeat=12)), dtype=object
    ).reshape(-1, 4, 3)

    def determinant(a, b, c):
        return sum(
            a[:, i]
            * (
                b[:, (i + 1) % 3] * c[:, (i + 2) % 3]
                - b[:, (i + 2) % 3] * c[:, (i + 1) % 3]
            )
            for i in range(3)
        )

    first = determinant(box[:, 0], box[:, 1], box[:, 2])
    second = determinant(box[:, 0], box[:, 1], box[:, 2] + box[:, 3])
    if first.max() >= 0 or second.max() >= 0:
        raise ValueError("unresolved orientation")
    # Same sign throughout the box gives a convex combination of the
    # corner ratios, with the denominator absorbed in the weights.
    ratios = second / first
    cross = [
        box[:, 0, i] * box[:, 1, (i + 1) % 3] - box[:, 0, (i + 1) % 3] * box[:, 1, i]
        for i in range(3)
    ]
    area_max = max(sum(map(abs, cross)))
    return measured, {
        "step_projections": measured.tolist(),
        "height_ratio": [min(ratios) - 1e-10, max(ratios) + 1e-10],
        "cross_norm_one_upper": float(area_max) * multiplier**2 + 1e-10,
        "normal_speed_floor_per_write": [
            -max(x) * multiplier / (4 * area_max) - 1e-10 for x in (first, second)
        ],
        "det_integer_extrema": [[int(q.min()), int(q.max())] for q in (first, second)],
        "pad_in_count_units": pad,
        "det_bounds": [
            [
                float(q.min()) * multiplier**3 - 1e-10,
                float(q.max()) * multiplier**3 + 1e-10,
            ]
            for q in (first, second)
        ],
        "radius": 0.007,
    }


def check_velocity(measured, coef):
    # Prediction from the first three signed transfers. The measured
    # fourth transfer supplies an independent check of the closure.
    residual = []
    for j in range(3):
        s = [IV.mpf(y) + IV.mpf([-0.007, 0.007]) for y in measured[:, j]]
        r = s[3] + sum((1 - x) * z for x, z in zip(coef, s[:3], strict=True))
        residual.append(bounds(r))
    return residual


def one_bit(measured, same, other, j):
    # Only three signed projections from the colour track enter either
    # hypothesis. Use the midpoint of the guaranteed gap as threshold.
    q = [IV.mpf(y) + IV.mpf([-0.007, 0.007]) for y in measured[:, j]]

    def forecast(coef):
        return bounds(-sum(a * b for a, b in zip(coef, q[:3], strict=True)))

    plus, minus = forecast(same), forecast(other)
    if plus[0] <= minus[1]:
        raise ValueError("insufficient scalar projection")
    cut = (plus[0] + minus[1]) / 2
    return {
        "pilot_index_zero_based": j,
        "same": plus,
        "opposite": minus,
        "cut": cut,
        "lower_step": bounds(-sum(q)),
    }


def held(team, i, j):
    [[_, _, length, a, b, c]] = [row for row in team["held"] if set(row[:2]) == {i, j}]
    n = a + b + c
    mean = SCALE * length**2 * (c - a) / n
    radius = SCALE * length**2 * sqrt(2 * log(4 / RISK) / n)
    return [mean - radius, mean + radius]


def report():
    raw, path, clock, counts = map(
        read, ["turn_records", "end_path", "tap_join", "end_counts"]
    )
    for d in (raw, path, clock, counts):
        assert d["source"]["manifest_sha256"] == MANIFEST
    labels = path["example"]["labels"]
    assert labels == ["AE", "BA", "CB", "DC"]
    check = counts["verification"]["AE_BA_CB_DC_count"]
    # Trial labels are keyed to these private appointment names. The
    # independent exterior meter recovers their durations on other copies.
    private = {"152": ["0", "16", "85", "37"], "153": ["0", "26", "71", "45"]}
    times = [
        [t["field_writes"][i] for i in private[str(t["material_home"])]]
        for t in clock["teams"]
    ]
    assert times[0] == times[1] == [0, 4, 12, 16]
    rates = read("contrast")["optimal"]
    i, j = MARK[labels[-1][0]], MARK[labels[0][1]]
    # Withhold every direct range report on the two unmatched tips.
    train = {k: v for k, v in rates.items() if set(map(int, k.split(">"))) != {i, j}}
    assert len(train) == 9
    f, g = [frame(labels, train, s) for s in (1, -1)]
    teams = {}
    for home in ("152", "153"):
        m, r = orientation(raw, home, labels)
        teams[home] = dict(
            **r,
            lower_first_displacement_projection=(-m.sum(axis=0)).tolist(),
            one_bit=one_bit(
                m, coefficients(f, labels), coefficients(g, labels), int(home == "152")
            ),
            predicted_velocity_closure=check_velocity(m, coefficients(f, labels)),
            reflected_velocity_closure=check_velocity(m, coefficients(g, labels)),
            held_square_hoeffding=held(raw["teams"][home], i, j),
        )
    return {
        "source": raw["source"],
        "marker_key": MARK,
        "reports": labels,
        "monitored_occurrences": check,
        "trials": counts["reserved_trials"],
        "writes": times[0],
        "home_marks": [p["field_writes"] for p in clock["teams"]],
        "appointment_order": private,
        "optional_modular_units_per_write": [
            t["modular_units_per_field_write"] for t in clock["teams"]
        ],
        "rate_allowance": RATE_ERROR,
        "simultaneous_confidence": 1 - 2 * RISK,
        "same": geometry(f, labels, times[0]),
        "reflected": geometry(g, labels, times[0]),
        "receivers": teams,
        "held_contrast_square": bounds(heard(i, j, rates) ** 2),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
