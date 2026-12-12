"""Two exterior loop experiments on the same aperture with a disjoint optical calibration."""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from .....electric import repair_terms
from .instrument import (
    LDC,
    balance,
    enroll,
    neighbourhood,
    openings,
    regional_input,
    require,
    rest_tree,
)

# Each row gives the two exterior receiving seams on the three resealed enrollments.
RECEIVERS = {
    (59, 57): [(40, 56), (41, 58)],
    (59, 58): [(52, 56), (54, 57)],
    (59, 56): [(58, 76), (57, 77)],
    (22, 9): [(28, 31), (21, 23)],
}


def collider():
    source = LDC / "science/sphere_light"
    prior = sys.path.copy()
    sys.path.insert(0, str(source))
    try:
        import chart
        import light
    finally:
        sys.path[:] = prior
    digests = {}
    for module in (chart, light):
        path = source / (module.__name__ + ".py")
        require(
            Path(module.__file__).resolve() == path.resolve(),
            "Different chart module in Python cache",
        )
        digests[path.name] = sha256(path.read_bytes()).hexdigest()
    return chart.build, light.Stepper, digests


def edge(chart, i):
    return int(chart.seam_a[i]), int(chart.seam_b[i])


def loop(chart, j):
    col = chart.C[:, j].toarray().ravel()
    return tuple(sorted((*edge(chart, i), int(col[i])) for i in np.flatnonzero(col)))


def channels(chart, face, receive):
    """Find all closed launches that isolate the requested face at the chosen receiver."""
    C = chart.C.toarray().astype(int)
    i = next(i for i in range(chart.S) if edge(chart, i) == receive)
    (others,) = (j for j in np.flatnonzero(C[i]) if j != face)
    for j in np.flatnonzero(C.T @ C[:, face]):
        if j == face or C[:, others] @ C[:, j]:
            continue
        coef = int(-C[i, face] * (C[:, face] @ C[:, j]))
        if abs(coef) == 1:
            yield loop(chart, j), (int(j), i, coef)


def station(step, chart, readings, background, direction):
    """Change of a seam relative to the matched blank, in 1/18 charge-third divisions."""
    E = background.copy()
    for col, (j, _, _) in enumerate(readings):
        E[:, col] += direction * chart.C[:, j].toarray().ravel()
    step.step(E, np.zeros((chart.F, E.shape[1])))
    return np.array([E[i, col] for col, (_, i, _) in enumerate(readings)])


def pulse_bank(Stepper, chart, readings, backgrounds):
    step = Stepper(chart)
    n = len(readings)
    require(all(not chart.C[i, j] for j, i, _ in readings), "Direct launch at receiver")
    E = np.asarray(backgrounds).T
    launches = np.column_stack(
        [chart.C[:, j].toarray().ravel() for j, _, _ in readings]
    )
    # All branches use identical native bookings and matched blanks.
    baseline = E.copy()
    step.step(baseline, np.zeros((chart.F, E.shape[1])))
    raw = []
    for col, (j, i, _) in enumerate(readings):
        bank = E + launches[:, col : col + 1]
        step.step(bank, np.zeros((chart.F, E.shape[1])))
        selected = (bank[i] - baseline[i]) * 18
        units = int(np.rint(selected[0]))
        require(
            abs(units) > 0 and max(abs(selected - units)) < 1e-10,
            "Inconsistent field meter",
        )
        # Exact, independent incidence sum for the step. Only the two faces
        # sharing the receiver can contribute. The unmarked background cancels.
        C = chart.C.toarray().astype(int)
        exact = sum(
            Q(-12 * int(C[i, f] * (C[:, f] @ C[:, j])), int(chart.area6[f]))
            for f in np.flatnonzero(C[i])
        )
        require(exact == units, "Rounded pilot disagrees with exact native impulse")
        raw.append(units)
    zero = np.zeros((chart.S, n))
    for direction in (0, -1, 2):
        control = station(step, chart, readings, zero, direction)
        np.testing.assert_allclose(18 * control, np.array(raw) * direction, atol=1e-12)
    return raw


def backgrounds(chart, center, peers, k):
    """Build field backgrounds independently for every accepted opening and both strict exits."""
    index = {edge(chart, i): i for i in range(chart.S)}
    outer = neighbourhood(vars(chart), center, peers)
    paths = rest_tree(chart, center, peers)
    all_fields, exterior = [], []
    for word in openings(k):
        sites, bonds = regional_input(center, peers, outer, k, word)
        fields, stock = balance(center, peers, paths, sites, bonds)
        exterior.append(sum(f * f for e, f in fields.items() if e not in bonds))
        first = next(iter(bonds))
        a, b = first
        for t in repair_terms(sites[a], sites[b], bonds[first])[:2]:
            E = np.zeros(chart.S)
            for (v, w), f in (fields | {first: t.flux}).items():
                E[index[min(v, w), max(v, w)]] = f if v < w else -f
            divergence = np.zeros(chart.owners)
            np.add.at(divergence, chart.seam_a, E)
            np.add.at(divergence, chart.seam_b, -E)
            target = np.zeros(chart.owners)
            for owner, q in stock.items():
                target[owner] = q
            target[a], target[b] = (0, -3) if t.left == 4 else (-3, 0)
            np.testing.assert_array_equal(divergence, target)
            all_fields.append(E)
    return all_fields, sum(exterior) / len(exterior)


def calibrate(wiring, center, peers, build, Stepper):
    """Read the response of an independent regular hexagon with no shared owner."""
    c = build(wiring, observer=center)
    excluded = {center, *peers}
    for f in range(c.F):
        sides = loop(c, f)
        if (
            len(sides) != 6
            or c.natives[f] != 1
            or any({a, b} & excluded for a, b, _ in sides)
        ):
            continue
        for a, b, _ in sides:
            for other, reading in channels(c, f, (a, b)):
                if any({u, v} & excluded for u, v, _ in other):
                    continue
                (units,) = pulse_bank(Stepper, c, [reading], [np.zeros(c.S)])
                require(units == 2 * reading[2], "Pilot changed")
                return dict(face=f, launch=other, receiver=[a, b], units=units), abs(
                    units
                )
    raise ValueError("Need a regular isolated pilot")


def survey(wiring, center, peers):
    build, Stepper, _ = collider()
    pilot, scale = calibrate(wiring, center, peers, build, Stepper)
    charts = [
        build(enroll(wiring, center, closed), observer=center) for closed in peers
    ]
    marked = list(map(int, wiring["peers"][center])).index(peers[0])
    faces = [int(c.face[3 * center + (marked + 2) % 3]) for c in charts]
    methods = []
    for recv in RECEIVERS[center, peers[0]]:
        candidates = [
            dict(channels(c, f, recv)) for c, f in zip(charts, faces, strict=True)
        ]
        common = sorted(set.intersection(*(set(v) for v in candidates)))
        require(len(common) == 1, "No unique common launch")
        methods.append(
            dict(
                receiver=recv,
                launch=common[0],
                rules=[v[common[0]] for v in candidates],
            )
        )
    masks = []
    for k, c in enumerate(charts):
        fields, external = backgrounds(c, center, peers, k)
        rules = [m["rules"][k] for m in methods]
        readings = pulse_bank(Stepper, c, rules, fields)
        areas = [
            Q(scale * s, units)
            for (_, _, s), units in zip(rules, readings, strict=True)
        ]
        f = faces[k]
        native = list(map(int, c.face[3 * center : 3 * center + 3]))
        require(
            areas[0] == areas[1] == Q(int(c.area6[f]), 6),
            "Held launch or chart disagrees",
        )
        require(
            sorted(int(c.area6[j]) for j in set(native)) == [6, 12],
            "Irregular footprint",
        )
        masks.append(
            dict(
                closed=peers[k],
                face=f,
                receipts=readings,
                area_in_pilot_units=int(areas[0]),
                native_corners=native,
                total_incident_area=3,
                release_owners_in_component=c.V,
                backgrounds=len(fields),
                exterior_field_squared=str(external),
            )
        )
    return dict(pilot=pilot, loop_tests=methods, masks=masks)
