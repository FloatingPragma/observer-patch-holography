"""Compare a gapless speed, a signed fringe and a scalar field action on six holders."""

from itertools import pairwise
from math import asin, pi, sin, sqrt

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ...runner import check
from ...research.free_records.box import cli
from . import planck
from .apparatus import wiring

PATH = (36, 39, 37, 78, 20, 23)
EDGES = tuple(pairwise(PATH))
ERROR = 1e-8  # Sensitivity per simulated raw probability, including controls.
PAD = 1e-12
ANGLES = (0, 0.1, pi / 3, -pi / 3)
Z = np.array([1, 0], complex)
PROBES = (Z, np.array([1, 1]) / sqrt(2), np.array([1, 1j]) / sqrt(2))


def book(links, f):
    """Use a common exterior on all six placements within a preparation."""
    assert [links[e] for e in EDGES] == [4, 24, 21, 23, 15]
    return alternating(links, f, PATH)


def alternating(links, f, path):
    """Close an even open path with one fixed exterior for all positions."""
    assert len(path) >= 6 and len(path) % 2 == 0 and not set(path) & {0, 1, 2, 3}
    edges = tuple(pairwise(path))
    order = tuple(sorted(edges, key=links.__getitem__))
    charged = f is not None
    label = 5 if charged else 4
    fields = {
        e: ((f if j % 2 == 0 else -3 - f) + 3 * (j < 2)) if charged else 0
        for j, e in enumerate(edges)
    }
    stock = {a: label if a == path[2] else 0 for a in path}
    s = Sector(order, stock, [fields[e] for e in order])
    assert [{order[j] for j in layer} for layer in s.layers] == [
        set(edges[::2]),
        set(edges[1::2]),
    ]
    graph = nx.Graph()
    graph.add_edges_from(sorted(links))
    graph.remove_edges_from(edges)
    held = {1: 1, 2: 1, 3: 1} if charged else {}
    demand = dict.fromkeys(graph, 0) | held
    demand[path[2]] = -3 if charged else 0
    for (a, b), value in fields.items():
        demand[a] -= value
        demand[b] += value
    outside = {}
    for parent, child in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if demand[child]:
            outside[child, parent] = demand[child]
            demand[parent] += demand[child]
    assert demand[0] == 0
    ix = []
    for w, flux in zip(s.words, s.fluxes, strict=True):
        pos = s.owners[w.index(label)]
        ix.append(path.index(pos))
        net = dict.fromkeys(graph, 0)
        for (a, b), e in (outside | dict(zip(order, flux, strict=True))).items():
            assert links[a, b] == links[b, a] > 0
            net[a] += e
            net[b] -= e
        assert {a: q for a, q in net.items() if q} == (
            held | {pos: -3} if charged else {}
        )
    return s, np.argsort(ix), sorted([a, b, e] for (a, b), e in outside.items())


def centre(s, order, k, input_ray, copied=False):
    """Unconditional central outputs, including the two unobserved outer cells as misses."""
    cells = np.exp(1j * (k + pi) * np.arange(-1, 2))
    wave = np.kron(cells, input_ray) / sqrt(3)
    v = np.zeros(6, complex)
    v[order] = wave

    def terminal(x):
        out = s.evolve(2, x)[order][2:4]
        return np.array(
            [
                abs(out[1]) ** 2,
                abs(np.vdot(input_ray, out)) ** 2,
                np.vdot(out, out).real,
            ]
        )

    if copied:
        return sum(abs(a) ** 2 * terminal(e) for a, e in zip(v, np.eye(6), strict=True))
    return terminal(v)


def bounds(x, eps=ERROR):
    return [max(0.0, x - eps - PAD), min(1.0, x + eps + PAD)]


def decode(p, plus, minus):
    """Infer the half-gap without inserting the charge, field or calendar rate."""
    lo, hi = bounds(p)
    if not 0 < lo <= hi < 1:
        raise ValueError("Unresolved contact")
    contrasts = [4 * x * (1 - x) for x in (lo, hi)]
    low = min(contrasts)
    high = 1 if lo <= 0.5 <= hi else max(contrasts)
    y = 3 * abs(plus - minus)
    z0 = max(0, (y - 6 * ERROR) / high - PAD)
    z1 = (y + 6 * ERROR) / low + PAD
    if z1 >= 1:
        raise ValueError("Unresolved fringe branch")
    phases = [asin(z0) / 2, asin(z1) / 2]
    mass = [
        max(0.0, 2 * sqrt(1 - hi) * sin(phases[0]) - PAD),
        2 * sqrt(1 - lo) * sin(phases[1]) + PAD,
    ]
    gap = [2 * asin(max(0, x) / 2) for x in mass]
    return dict(p=[lo, hi], theta=phases, coefficient=mass, half_gap=gap)


def projection(row):
    """Three independent input and measurement bases recover the squared half trace."""
    readings = row["terminal"]
    total = sum(x[1] for x in readings)
    return bounds((3 * total - 1) / 2, 4.5 * ERROR)


def predicted(fit, k):
    a, b = fit["coefficient"]
    lo, hi = fit["p"]
    values = [1 - q * q / 2 - 2 * p * sin(k / 2) ** 2 for q, p in ((b, hi), (a, lo))]
    assert min(values) > 0
    return [values[0] ** 2 - PAD, values[1] ** 2 + PAD]


def compare(links, f):
    s, ix, exterior = book(links, f)
    p = float(abs(s.evolve(1)[ix[3]]) ** 2)
    fringes = []
    copied = []
    for k in (pi / 2, -pi / 2):
        fringes.append(float(centre(s, ix, k, Z)[0]))
        copied.append(float(centre(s, ix, k, Z, True)[0]))
    fit = decode(p, *fringes)
    checks = []
    for k in ANGLES:
        row = dict(k=k, terminal=[centre(s, ix, k, u).tolist() for u in PROBES])
        actual = projection(row)
        forecast = predicted(fit, k)
        assert max(actual[0], forecast[0]) <= min(actual[1], forecast[1])
        checks.append(dict(**row, observed=actual, predicted=forecast))
    return dict(
        field=f,
        exterior=exterior,
        crossing=p,
        fringes=fringes,
        copied=copied,
        fit=fit,
        checks=checks,
    )


def source_fit(fit):
    """Recover the source coefficients on the first lobe, using the f=-1 panel."""
    pairs = list(zip(fit["p"], fit["coefficient"], strict=True))

    def scale(p, mu):
        x = sqrt(p + mu**2 / 4)
        if not 0 < x < 1:
            raise ValueError("Need a short contact")
        return asin(x) / x

    def endpoints(fn):
        return [
            fn(p, mu) * scale(p, mu) + sign * PAD
            for (p, mu), sign in zip(pairs, (-1, 1), strict=True)
        ]

    return dict(
        exchange=endpoints(lambda p, mu: sqrt(p)),
        absolute_chi=endpoints(lambda p, mu: mu / 3),
    )


def units(interval):
    ev = [planck.ev(x, 2) for x in interval]
    return dict(eV=ev, kg=[planck.equivalent_kg(x) for x in ev])


def analyze(row, speed2):
    fit = row["fit"]
    a, b = fit["half_gap"]
    p, q = fit["p"]
    assert 0 < a <= b < pi / 2
    inertia = [sin(a) / q, sin(b) / p]
    effective = [inertia[0] * speed2[0], inertia[1] * speed2[1]]
    needed = [p * a / sin(a), q * b / sin(b)]
    mu = fit["coefficient"]
    normalized = [mu[0] / sqrt(q), mu[1] / sqrt(p)]
    return dict(
        inertia=inertia,
        spatial_mass=normalized,
        required_speed_squared=needed,
        inertia_times_neutral_speed_squared=effective,
        nominal_half_gap=units([a, b]),
        nominal_inertia_scale=units(effective),
        seconds_per_tick_if_half_gap_511keV=[
            planck.HBAR * x / (2 * 511000 * planck.ELEMENTARY_CHARGE) for x in (a, b)
        ],
    )


def read(mounted=False):
    info, links = wiring(mounted)
    ref = compare(links, None)
    charged = [compare(links, f) for f in (-1, 0)]
    c = ref["fit"]["p"]
    for row in charged:
        row.update(analyze(row, c))
        assert row["required_speed_squared"][0] > c[1]
        assert row["inertia_times_neutral_speed_squared"][1] < row["fit"]["half_gap"][0]
        assert row["fit"]["p"][1] < c[0]
    x, y = [r["spatial_mass"] for r in charged]
    fit = source_fit(charged[0]["fit"])
    from .one_calibration import delivery

    return dict(
        calibration=fit,
        port_predictions=delivery(fit),
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        seed=info["seed"],
        holders=list(PATH),
        raw_error=ERROR,
        neutral=ref,
        charged=charged,
        spatial_ratio=[y[0] / x[1], y[1] / x[0]],
        absolute_rest_energy=None,
    )


def verify(actual, expected):
    """Apply the replay's absolute tolerance in radians per two-count sweep."""
    from copy import deepcopy

    def in_radians(receipt):
        result = deepcopy(receipt)
        scales = units([1.0])
        seconds = planck.HBAR / (2 * 511000 * planck.ELEMENTARY_CHARGE)
        for row in result["charged"]:
            for name in ("nominal_half_gap", "nominal_inertia_scale"):
                for unit, (scale,) in scales.items():
                    row[name][unit] = [x / scale for x in row[name][unit]]
            key = "seconds_per_tick_if_half_gap_511keV"
            row[key] = [x / seconds for x in row[key]]
        return result

    check(in_radians(actual), in_radians(expected))


if __name__ == "__main__":
    cli(read, __file__, verify=verify)
