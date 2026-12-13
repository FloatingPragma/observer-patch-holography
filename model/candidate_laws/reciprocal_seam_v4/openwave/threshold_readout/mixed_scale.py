"""Connected charge phases on disjoint integer circulation supports."""

from itertools import pairwise, product
import json

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import Sector
from ...research.free_records.box import cli
from . import collapse

GUIDE = (14, 32, 35, 34, 73, 53, 55, 54, 57, 77, 79, 76)
EDGES = list(pairwise(GUIDE))
SIGNS = tuple(product((-1, 1), repeat=2))
# Same incident middle wave, different assignment to two independent probes.
PROFILES = {
    "broad": ([1, 1, 0, -1, -1], (1, 2), 3),
    "fine": ([1, -1, 0, 1, -1], (1, 2), 3),
    "middle": ([1, 0, -1, 0, 1], (1,), 2),
    "regrouped": ([1, 0, -1, 0, 1], (1, 5), 2),
}


def wiring(mounted=False):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())
    record = next(
        r for r in runs["runs"] if r["level"] == 1 and r["seed"] == info["seed"]
    )
    with np.load(source.RUNS / record["archive"]) as a:
        raw = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    levels = {
        (i, int(j)): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row
    }
    assert all(levels[j, i] == r > 0 for (i, j), r in levels.items())
    graph = nx.Graph(sorted(levels))
    graph.remove_edges_from(EDGES)
    # Same balancing stocks as the extent comparison, now on a different path.
    stock = {0: -3, 1: -3, 2: -3, 3: 1}
    need = {i: stock.get(i, 0) for i in graph}
    need.update(dict.fromkeys(GUIDE, 1))
    need[GUIDE[0]] = need[GUIDE[-1]] = -1
    base = []
    for a, b in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if need[b]:
            base.append([b, a, need[b]])
            need[a] += need[b]
            need[b] = 0
    assert not any(need.values())
    return dict(
        release=source.RELEASE,
        seed=info["seed"],
        manifest_sha256=info["manifest_sha256"],
        archive_sha256=info["archive_sha256"],
        holders=list(GUIDE),
        priorities=[levels[e] for e in EDGES],
        exterior=base,
        exterior_charges=[list(i) for i in stock.items()],
    ), graph


def profiles(n, name):
    raw, first, den = PROFILES[name]
    q = np.array(raw)
    a = q * np.isin(np.arange(1, 6), first)
    b = q - a
    if n == 12:
        a, b = (np.r_[v, 0, -v[::-1]] for v in (a, b))
    return a, b, n // den * (2 if name == "fine" else 1)


def routes(graph, a, b):
    groups = [np.flatnonzero(x) for x in (a, b)]
    for i, j in [(0, 1), (1, 0)]:
        h = graph.copy()
        h.remove_nodes_from(v for k in groups[j] for v in EDGES[k])
        r = graph.copy()
        out = {}
        try:
            for k in groups[i]:
                out[int(k)] = nx.shortest_path(h, *EDGES[k][::-1])
                r.remove_nodes_from(out[int(k)])
            for k in groups[j]:
                out[int(k)] = nx.shortest_path(r, *EDGES[k][::-1])
            return [[k + 1, path] for k, path in sorted(out.items())]
        except nx.NetworkXNoPath:
            continue
    raise ValueError("No disjoint return found")


def exterior_square(chart, paths, u):
    currents = {}

    def add(i, j, x):
        edge = tuple(sorted((i, j)))
        currents[edge] = currents.get(edge, 0) + (x if i < j else -x)

    for i, j, x in chart["exterior"]:
        add(i, j, x)
    for cut, path in paths:
        for i, j in pairwise(path):
            add(i, j, int(u[cut - 1]))
    return sum(x * x for x in currents.values())


def sector(chart, u, neutral=False, marker=0):
    n = len(u) + 1
    names = dict.fromkeys(GUIDE[:n], 0 if neutral else 1)
    names[GUIDE[marker]] = 4 if neutral else 5
    order = np.argsort(chart["priorities"][: n - 1], kind="stable")
    field = np.where(np.arange(n - 1) < marker, 2, -2) + u
    s = Sector(
        [EDGES[k] for k in order], names, [0] * (n - 1) if neutral else field[order]
    )
    assert len(s.layers) == 3
    return s, order


def returns(s):
    times = [*range(collapse.TRAIN + 1), collapse.HOLD]
    z = np.array([s.evolve(3 * t)[0] * np.exp(3j * t * s.electric[0]) for t in times])
    ports = (1 + np.column_stack((z.real, z.imag))) / 2
    theta, err = collapse.decode(ports, len(s.words))
    extended = np.r_[z[:-1], z[-2:0:-1].conj()]
    i = np.arange(collapse.TRAIN)
    minimum = np.linalg.eigvalsh(extended[i - i[:, None]])[-len(theta)]
    assert minimum > 0.009 and min(np.diff(theta)) > 0.004
    assert theta[0] > -0.7 and theta[-1] < 4.1
    return dict(
        ports=ports.tolist(),
        angles=theta.tolist(),
        held_error=err,
        gram_minimum=float(minimum),
    )


def ruler(chart, n):
    u = np.zeros(n - 1, int)
    s, _ = sector(chart, u, neutral=True)
    at = np.array([GUIDE.index(s.owners[w.index(4)]) for w in s.words])
    h = []
    for j in range(1, n):
        v = np.sqrt(2 / n) * np.cos(np.pi * j * (at + 0.5) / n)
        h.append(sum(np.linalg.norm(v - v[perm]) ** 2 / 4 for perm in s.swaps))
    return np.array(h)


def calibrate(chart, graph, n, h):
    zero = np.zeros(n - 1, int)
    reference = returns(sector(chart, zero)[0])
    gap = reference["angles"][1] - reference["angles"][0]
    g = np.arctan2(np.sin(gap / 2), np.cos(gap / 2) - 1 + h[0])
    probe = zero.copy()
    probe[2] = 1
    s, order = sector(chart, probe, marker=2)
    assert order[0] == 2 and 0 in s.layers[0]
    v = s.evolve(1)
    p = float(abs(v[s.swaps[0, 0]]) ** 2)
    odd = float(np.linalg.norm(v - v[s.swaps[0]]) ** 2 / 4)
    chi = 2 * g * (0.5 - odd) / (8 * p)
    return dict(
        reference=reference,
        gap=float(gap),
        g=float(g),
        chi=float(chi),
        transfer=p,
        odd=odd,
        bypass=routes(graph, probe, zero),
    )


def forecast(u, g, chi):
    # Different scheduling, one diagonal price per layer, same three counts.
    d = np.diag(8 * chi * np.r_[0, np.cumsum(u)])
    diff = np.diff(np.eye(len(d)), axis=0)
    f = np.eye(len(d))
    for edges in (diff[::2], diff[1::2], diff[:0]):
        f = expm(-1j * (d + g * edges.T @ edges)) @ f
    return float(np.min((-np.angle(np.linalg.eigvals(f)) + 1) % (2 * np.pi) - 1))


def cross_ports(endpoint, extra=0):
    # Read the joint event of a particular output port and lower at holder 14.
    rows = []
    for y in (-1, 1):
        a, b = [endpoint[x, y] * np.exp(-3j * extra * x * y) for x in (-1, 1)]
        row = [float(abs(v) ** 2) for v in (a, b)]
        row += [float(abs(a + z * b) ** 2 / 4) for z in (1, -1j)]
        rows.append(row)
    return rows


def offset(rows):
    z = []
    for a, b, p, q in rows:
        z.append((2 * p - (a + b) / 2) + 1j * (2 * q - (a + b) / 2))
    assert min(map(abs, z)) > 0.49
    return float(-np.angle(z[1] / z[0]))


def compare(chart, graph, n, name, h, cal):
    a, b, mode = profiles(n, name)
    paths = routes(graph, a, b)
    k = np.arccos(1 - h[mode - 1])
    unit = np.sqrt(2 / n) * np.sin(k * np.arange(1, n))
    np.testing.assert_allclose(
        unit, (a + b) / np.linalg.norm(a + b), atol=1e-13, rtol=0
    )
    prediction = sum(
        x * y * forecast(x * a + y * b, cal["g"], cal["chi"]) for x, y in SIGNS
    )
    endpoint = {}
    trials = []
    relative = 0.0
    for x, y in SIGNS:
        u = x * a + y * b
        s, _ = sector(chart, u)
        outside = exterior_square(chart, paths, u) + 4 * (12 - n)
        endpoint[x, y] = s.evolve(3)[0] * np.exp(-3j * outside / 108)
        trial = returns(s)
        trials.append(dict(x=x, y=y, external_square=outside, **trial))
        relative += x * y * trial["angles"][0]
    bank = cross_ports(endpoint)
    shift = offset(bank)
    assert abs(shift) < 1e-12 and abs(prediction - relative - shift) < 1e-11
    result = dict(
        a=a.tolist(),
        b=b.tolist(),
        closures=paths,
        wave_number=float(k),
        forecast=prediction,
        corners=trials,
        cross_ports=bank,
        common_shift=shift,
        mixed=relative + shift,
        per_norm=float((relative + shift) / np.linalg.norm(a) / np.linalg.norm(b)),
    )
    if name == "middle":
        changed = cross_ports(endpoint, 0.0025)
        assert abs(offset(changed) - 0.03) < 1e-12
        result["scalar_control"] = dict(
            cross_ports=changed, mixed=relative + offset(changed)
        )
    return result


def resolution(n, h, cal):
    eps = 1e-8
    eta = collapse.TRAIN * 2 * np.sqrt(2) * eps

    def phase_error(lam):
        return 2 * np.arcsin(eta / (lam - eta))

    assert cal["reference"]["gram_minimum"] > 0.18
    assert phase_error(0.18) < 0.000012
    assert phase_error(0.009) < 0.000227
    assert 4 * phase_error(0.009) + 2 * np.arcsin(3 * np.sqrt(2) * eps / 0.49) < 0.00091
    for sign in (-1, 1):
        half = cal["gap"] / 2 + sign * 0.000012
        g = np.arctan2(np.sin(half), np.cos(half) - 1 + h[0] - sign * eps * (n - 1))
        p = cal["transfer"] - sign * eps
        o = cal["odd"] - sign * eps
        chi = g * (0.5 - o) / (4 * p)
        assert 4 * (6 * abs(g - cal["g"]) + 96 * abs(chi - cal["chi"])) < 0.0054
    return dict(probability_error=eps, mixed_error=0.00091, forecast_error=0.0054)


def read(mounted=False):
    chart, graph = wiring(mounted)
    guides = {}
    for n in (6, 12):
        h = ruler(chart, n)
        cal = calibrate(chart, graph, n, h)
        panels = {}
        for name in PROFILES:
            if name == "regrouped" and n == 12:
                continue
            panels[name] = compare(chart, graph, n, name, h, cal)
        guides[str(n)] = dict(
            neutral=h.tolist(),
            calibration=cal,
            panels=panels,
            resolution=resolution(n, h, cal),
        )
    return dict(chart=chart, guides=guides)


if __name__ == "__main__":
    cli(read, __file__)
