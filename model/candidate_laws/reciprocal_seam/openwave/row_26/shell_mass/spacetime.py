"""Compare the six-owner spacetime description with productive native record histories."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import pi, log, sqrt
from pathlib import Path
import json
from scipy.integrate import quad
from scipy.optimize import brentq
import sympy as sp

from ..rim_capacity.acquire import (
    GUARD,
    PRIVATE,
    POSITIONS,
    OUTSIDE,
    inventory,
    relay,
    require,
)


def counts(events, earlier):
    samples = []
    matrix = [0] * 4  # native order bit, chart order bit
    for p, q in combinations(events, 2):
        delta = [
            100 * (q[1] - p[1]),
            *[b - a for a, b in zip(POSITIONS[p[0]], POSITIONS[q[0]], strict=True)],
        ]
        interval = delta[0] ** 2 - sum(v * v for v in delta[1:])
        actual = p in earlier(q)
        prediction = interval > 0 and delta[0] > 0
        matrix[2 * int(actual) + int(prediction)] += 1
        samples.append((p, q, delta, interval, actual))
    return matrix, samples


def dyad(v, interval):
    return [
        sp.Rational((1 if i == j else 2) * v[i] * v[j], interval)
        for i, j in combinations_with_replacement(range(4), 2)
    ]


def directional_design(relations):
    links = [(p, q, v, d) for p, q, v, d, true in relations if true and d > 0]
    # Fixed rank-revealing design chosen from geometry before any directional
    # source reading. Verify it with rationals so platform-specific QR ties
    # cannot change the named event pairs.
    chosen = [
        ((1597173371, 0), (1597173370, 1)),
        ((1597173375, 0), (1597173373, 1)),
        ((1597173349, 0), (1597173370, 1)),
        ((1597173349, 0), (1597173351, 1)),
        ((1597173370, 0), (1597173349, 1)),
        ((1597173357, 0), (1597173359, 1)),
        ((1597173355, 0), (1597173354, 1)),
        ((1597173365, 0), (1597173373, 1)),
        ((1597173373, 0), (1597173370, 1)),
        ((1597173350, 0), (1597173351, 8)),
    ]
    by_pair = {(p, q): dyad(v, d) for p, q, v, d in links}
    selected = sp.Matrix([by_pair[pair] for pair in chosen])
    rank = selected.rank()
    require(rank == 10, "Ten distinct mathematical projections unavailable")
    home_dyads = sp.Matrix([by_pair[p, q] for p, q, _, _ in links if p[0] == q[0]])
    return dict(
        possible_timelike_dyad_rank=rank,
        stationary_home_dyad_rank=home_dyads.rank(),
        timelike_endpoint_pairs=chosen,
        component_error_amplification=str(
            max(sum(abs(z) for z in selected.inv().row(i)) for i in range(10))
        ),
    )


def geometry(owners, relations):
    # Integer ball certificate in the existing coordinates. No fit to acceleration.
    center = (-41, -11, 45)
    radius = 114
    width = 8
    distances = {
        o: sqrt(sum((x - y) ** 2 for x, y in zip(p, center)))
        for o, p in POSITIONS.items()
    }
    require(
        max(distances[o] for o in owners) < radius - width
        and min(v for o, v in distances.items() if o not in owners) > radius + width,
        "The area-changing collar must contain no station",
    )
    # Grant the OPH scale in this witness. The second static lapse has support near the centre.
    eta = 0.25
    delta_area = -log(5) / (264 * eta)
    eps = sp.Rational(1, 10000)
    lapse_support = 1
    require(min(distances.values()) > lapse_support, "Static lapse reaches a station")
    # Null coordinate speeds in the lapse comparison are at most 1+epsilon.
    max_speed = 1 + eps * lapse_support**2
    for _, _, v, _, actual in relations:
        distance2 = sum(n * n for n in v[1:])
        if not actual:
            require(
                distance2 > (max_speed * v[0]) ** 2,
                "A previously spacelike marked pair became reachable",
            )
    # Static isotropic lapse N=1+epsilon |x|² near centre at N=1, grad N=0.
    # The lapse contribution is R_00 = ΔN and delta R_ij = -N_ij. The
    # common spatial curvature cancels in the difference.
    ricci = sp.diag(6 * eps, -2 * eps, -2 * eps, -2 * eps)
    g = sp.diag(-1, 1, 1, 1)
    einstein = ricci - g * sp.trace(g * ricci) / 2
    u = sp.Matrix([sp.Rational(5, 3), sp.Rational(4, 3), 0, 0])
    require(
        einstein == sp.diag(0, 4 * eps, 4 * eps, 4 * eps)
        and (u.T * einstein * u)[0] == 64 * eps / 9,
        "Static lapse jet or moving contraction differs",
    )
    return dict(
        chart_center=center,
        coordinate_radius=radius,
        verified_empty_half_width=width,
        largest_source_radius=max(distances[o] for o in owners),
        nearest_exterior_radius=min(v for o, v in distances.items() if o not in owners),
        eta_assigned_to_comparison=eta,
        held_area_change=delta_area,
        alternative_lapse_epsilon=str(eps),
        maximum_null_speed=str(max_speed),
        rest_einstein_contrast="0",
        moving_einstein_contrast=str((u.T * einstein * u)[0]),
    )


def expanded_certificate(earlier, owners):
    rows = json.loads(Path(__file__).with_name("chart98.json").read_text())
    expect = {(o, v) for o in POSITIONS for v in range(6)} | {
        (o, 8) for o in (*owners, *OUTSIDE)
    }
    require(
        len(rows) == len(expect) == 98 and {(o, v) for o, v, *_ in rows} == expect,
        "Different recorded domain for the extended chart",
    )
    points = {(o, v): q for o, v, *q in rows}
    center = (-41000, -11000, 45000)
    all_d2 = {
        p: sum((v - c) ** 2 for v, c in zip(q[1:], center, strict=True))
        for p, q in points.items()
    }
    require(
        max(d for (o, _), d in all_d2.items() if o in owners) < 113000**2
        and min(d for (o, _), d in all_d2.items() if o not in owners) > 115000**2,
        "The six owners no longer occupy the same ball",
    )
    nearest_event_radius = sqrt(min(all_d2.values())) / 1000
    require(nearest_event_radius > 2, "A recorded event reaches the clock comparison")
    pairs = []
    order_count = 0
    ticks = []
    for p, q in combinations(points, 2):
        v = [b - a for a, b in zip(points[p], points[q], strict=True)]
        delta = v[0] ** 2 - sum(a * a for a in v[1:])
        # Same-version events need not have equal coordinate times, so check both directions.
        before = p in earlier(q)
        after = q in earlier(p)
        require(
            delta != 0
            and (delta > 0 and v[0] > 0) == before
            and (delta > 0 and v[0] < 0) == after,
            "Curved-reading seed chart fails a retained native pair",
        )
        pairs.append((v, before or after))
        order_count += int(before or after)
        ticks.append(abs(delta))
    return pairs, dict(
        named_events=len(rows),
        timelike_pairs=order_count,
        spacelike_pairs=len(pairs) - order_count,
        minimum_absolute_squared_interval=min(ticks),
        coordinate_units_per_original_chart_unit=1000,
        nearest_recorded_event_to_center=nearest_event_radius,
        smallest_radius_gap_in_chart_units=min(
            abs(sqrt(d) / 1000 - 114) for d in all_d2.values()
        ),
    )


def curved_ball(pairs):
    # h = [C/(1+k(r/R)^2)]^2 dx^2 is the stereographic metric of a
    # space form throughout the ball. Freeze its proper volume at 4 pi R^3/3.
    R = 114
    delta = -log(5) / 66  # eta=1/4 in the granted independent chart scale

    def scale(k):
        mean = quad(lambda x: 3 * x * x / (1 + k * x * x) ** 3, 0, 1, epsabs=1e-14)[0]
        return mean ** (-1 / 3)

    def area(k):
        return 4 * pi * R**2 * (scale(k) / (1 + k)) ** 2

    target = area(0) + delta
    k = brentq(lambda u: area(u) - target, 0, 1e-4, xtol=1e-15)
    C = scale(k)
    curvature = 4 * k / (R * R * C * C)
    volume = quad(lambda r: 4 * pi * r * r * (C / (1 + k * (r / R) ** 2)) ** 3, 0, R)[0]
    require(
        abs(volume - 4 * pi * R**3 / 3) < 1e-7
        and abs(area(k) - target) < 1e-9
        and k > 0,
        "Uniformly curved proper ball failed its two independent integral checks",
    )
    # A smooth cutoff beyond R gives 0 <= f(r) <= 4, with f=(r/R)^2
    # throughout the surveyed ball. Uniform speed bounds apply to ALL possible
    # curves, including curves leaving the region and taking shortcuts.
    F_min, F_max = C / (1 + 4 * k), C
    for v, timelike in pairs:
        dt = abs(v[0])
        distance = sqrt(sum(x * x for x in v[1:]))
        require(
            dt > F_max * distance if timelike else dt < F_min * distance / 1.0001,
            "Static curved reference or its alternative lapse changes a recorded relation",
        )
    # Independently differentiate the central metric jets in a local orthonormal chart.
    # At the origin all first derivatives vanish; only the quadratic coefficients enter.
    t, x, y, z = coords = sp.symbols("t x y z")
    K, e = sp.symbols("K e")
    s2 = x * x + y * y + z * z
    g0 = sp.diag(-1, 1, 1, 1)
    metric = sp.diag(-1 - 2 * e * s2, *[1 - K * s2 / 2] * 3)

    def ricci_entry(a, b):
        return sum(
            g0[c, c]
            * (
                sp.diff(metric[b, c], coords[c], coords[a])
                + sp.diff(metric[a, c], coords[c], coords[b])
                - sp.diff(metric[a, b], coords[c], 2)
                - sp.diff(metric[c, c], coords[a], coords[b])
            )
            / 2
            for c in range(4)
        )

    ricci = sp.Matrix(4, 4, ricci_entry)
    tensor = sp.simplify(ricci - g0 * sp.trace(g0 * ricci) / 2)
    require(
        tensor == sp.diag(3 * K, 4 * e - K, 4 * e - K, 4 * e - K),
        "Independent curvature-jet check failed",
    )
    velocity = sp.Matrix([sp.Rational(5, 3), sp.Rational(4, 3), 0, 0])
    moving = sp.expand((velocity.T * tensor * velocity)[0])
    eps = sp.Rational(1, 10000)
    require(moving == (59 * K + 64 * e) / 9, "Wrong boosted curvature projection")
    # Specify the quadratic lapse out to s=1/2. A smooth cutoff from there
    # to s=1 preserves the existing bound on all null speeds.
    clock_ratio = 1 + eps * sp.Rational(1, 2) ** 2
    return dict(
        reference_radius=R,
        held_area=area(k),
        fixed_proper_volume=volume,
        stereographic_k=k,
        central_length_scale=C,
        sectional_curvature=curvature,
        rest_einstein_component=3 * curvature,
        moving_speed="4/5",
        moving_einstein_uniform_clock=float(moving.subs({K: curvature, e: 0})),
        moving_einstein_varying_clock=float(moving.subs({K: curvature, e: eps})),
        proper_clock_radius="1/2",
        uniform_clock_ratio="1",
        varying_clock_ratio=str(clock_ratio),
        alternative_lapse_upper_bound=1.0001,
    )


def rest_source_weights(owners, peers):
    # Independent sharp bond calibration on this same six-owner source. At
    # equal volume only relative modular weights enter the held guard comparison.
    from ..rim_capacity.acquire import HERE

    saved = json.loads((HERE / "receipt.json").read_text())
    energy = {
        tuple(r["opening"]): Q(r["all_six_bonds"])
        for r in saved["resident_guard_bond_energy"]["readings"]
    }
    center = tuple(
        Q(a + b, 2) for a, b in zip(POSITIONS[GUARD], POSITIONS[PRIVATE], strict=True)
    )
    largest = max(
        sum((x - y) ** 2 for x, y in zip(POSITIONS[o], center)) for o in owners
    )
    radius = int(sqrt(largest)) + 1
    require(
        all(
            sum((x - y) ** 2 for x, y in zip(v, center)) > radius**2
            for o, v in POSITIONS.items()
            if o not in owners
        ),
        "Midpoint ball includes an exterior owner",
    )

    def numerator(p):
        return max(0, radius**2 - sum((x - y) ** 2 for x, y in zip(p, center)))

    point = {g: 3 * numerator(POSITIONS[g]) for g in (GUARD, PRIVATE)}
    bond = {}
    for g in point:
        bond[g] = sum(
            numerator([(Q(a) + b) / 2 for a, b in zip(POSITIONS[g], POSITIONS[o])])
            for o in peers(g).values()
        )
    for w in saved["conditional_words"]:
        opening = tuple(w["opening"])
        n = sum(opening[owners.index(g)] != 1 for g in point)
        require(
            w["distinct_full_completions"] == 5 ** (2 - n)
            and energy[opening] == Q(12, 5) + Q(243, 10) * n,
            "The independent premise readings do not share a sector dependence",
        )

    def ratio(weights):
        return str(weights[GUARD] / weights[PRIVATE])

    require(
        ratio(point) == "1" and ratio(bond) == "71903/71354",
        "The source-location control changed",
    )
    return dict(
        center=list(map(str, center)),
        radius=radius,
        openings=len(energy),
        energy_per_extra_extreme="243/10",
        entropy_per_extra_extreme="ln(5) at reference",
        measured_shared_to_private_ratio="1",
        at_guard_prediction=ratio(point),
        at_bond_midpoint_prediction=ratio(bond),
    )


def read(row, peers, owners):
    parents = {}
    for h in POSITIONS:
        _, successors, *_ = relay(
            h, inventory(h, peers, stop=8), row, peers, lambda *_: 0, stop=8
        )
        for p, children in successors.items():
            for q in children:
                parents.setdefault(q, set()).add(p)

    @cache
    def earlier(q):
        return {q}.union(*(earlier(p) for p in parents.get(q, ())))

    homes = sorted(set(owners) | set(OUTSIDE))
    original = [(o, 0) for o in sorted(POSITIONS)] + [
        (o, t) for t in (1, 8) for o in homes
    ]
    complete = [(o, t) for t in range(9) for o in sorted(POSITIONS)]
    registered, relations = counts(original, earlier)
    expanded, raw = counts(complete, earlier)
    require(registered == [250, 0, 0, 215], "Registered order was not reproduced")
    require(
        all((o, t) in parents for o, t in complete if t),
        "A clock report was never productive",
    )
    # Two actual windows with the same pair of stations and time difference.
    windows = {}
    clash = None
    for p, q, _, _, actual in raw:
        key = (p[0], q[0], q[1] - p[1])
        if key not in windows:
            windows[key] = (p, q, actual)
        elif clash is None and actual != windows[key][2]:
            clash = [windows[key], (p, q, actual)]
    require(
        clash is not None,
        "No held comparison distinguished stationary uniform-version chart times",
    )
    expanded_pairs, certificate = expanded_certificate(earlier, owners)
    certificate["constant_curvature_witness"] = curved_ball(
        expanded_pairs + [(v, actual) for _, _, v, _, actual in relations]
    )
    return dict(
        chart_98=certificate,
        regional_source=rest_source_weights(owners, peers),
        native_135_order=dict(
            events=complete,
            ancestry_hex=[
                format(
                    sum(1 << i for i, p in enumerate(complete) if p in earlier(q)), "x"
                )
                for q in complete
            ],
        ),
        registered_31=dict(native_by_chart_order=registered),
        extended_135=dict(
            native_by_chart_order=expanded, stationary_chart_witness=clash
        ),
        design=directional_design(relations),
        smooth_geometry=geometry(owners, relations),
    )
