"""One force and three local comparisons on an alternating Level 1 release."""

from itertools import pairwise
import json
import networkx as nx
import numpy as np

from ... import source
from ...dynamics import Sector, RATE
from ...research.free_records.box import cli
from ..threshold_readout.induced import calibration

PATH = (23, 20, 78, 37, 39, 36, 10)
# Order is x, y, z in the two sites of a cell.
PROBES = np.array([[1, 1], [1, 1j], [np.sqrt(2), 0]]) / np.sqrt(2)


def wiring(mounted=False):
    info = source.check_chart(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())
    run = next(q for q in runs["runs"] if q["level"] == 1 and q["seed"] == info["seed"])
    with np.load(source.RUNS / run["archive"]) as archive:
        raw = archive["primary_rows"]
        ports, _ = source.native_inputs(archive["neighbors"], archive["reverse"], raw)
    ranks = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    priorities = {
        (i, int(j)): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row
    }
    assert all(priorities[j, i] == v > 0 for (i, j), v in priorities.items())
    graph = nx.Graph(sorted(priorities))
    edges = list(pairwise(PATH))
    graph.remove_edges_from(edges)
    bypass = nx.shortest_path(graph, PATH[-1], PATH[0])
    fixed = {i: 0 for i in graph}
    fixed.update(dict.fromkeys(PATH, 1))
    fixed[PATH[0]] = fixed[PATH[-1]] = -1
    fixed[0] = -3
    exterior = []
    for parent, child in reversed(list(nx.bfs_edges(graph, 0, sort_neighbors=sorted))):
        if fixed[child]:
            exterior.append([child, parent, fixed[child]])
            fixed[parent] += fixed[child]
            fixed[child] = 0
    assert not any(fixed.values())
    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        seed=info["seed"],
        holders=list(PATH),
        priorities=[priorities[e] for e in edges],
        bypass=bypass,
        held_lower=0,
        exterior=exterior,
    )


def apparatus(chart, u, rate=RATE):
    from scipy.linalg import expm

    tags = dict.fromkeys(PATH, 1)
    tags[PATH[0]] = 5
    links = list(pairwise(PATH))
    edges = [links[i] for i in np.argsort(chart["priorities"])]
    s = Sector(edges, tags, [u - 2] * 6)
    assert [sorted(links.index(edges[i]) for i in layer) for layer in s.layers] == [
        [0, 2, 4],
        [1, 3, 5],
    ]
    at = np.array([PATH.index(s.owners[word.index(5)]) for word in s.words])
    perm = np.argsort(at)
    assert np.array_equal(
        np.array(s.fluxes)[perm][:, [edges.index(x) for x in links]],
        u + 2 - 4 * (np.arange(7)[:, None] <= np.arange(6)),
    )

    # The second arm deliberately changes only the contact rate.
    def release(x, counts):
        if rate == RATE:
            return s.evolve(counts, x[at])[perm]
        v = x[at]
        for i in range(counts):
            h = s._generator(s.layers[i % 2])
            d = np.diag(s.electric)
            v = expm(-1j * (d + (h - d) * rate / RATE)) @ v
        return v[perm]

    return release


def plane(p, a):
    x = np.arange(7)
    v = np.exp(1j * p * x) * a[x % 2]
    return v / np.linalg.norm(v)


def ports(v, i, j):
    # Two locations and the real and quarter-turn plus frequencies.
    a, b = v[i], v[j]
    return [
        float(abs(a) ** 2),
        float(abs(b) ** 2),
        float(abs(a + b) ** 2 / 2),
        float(abs(a - 1j * b) ** 2 / 2),
    ]


def cross(port):
    a, b, r, s = port
    return (r + 1j * s) - (1 + 1j) * ((a + b) / 2)


def spin(port, p):
    a, b = port[:2]
    z = 2 * cross(port) * np.exp(-1j * p)
    return np.array([z.real, z.imag, a - b]) / (a + b)


def impulse(chart, u, rate=RATE):
    launch = plane(0, PROBES[0])
    evolve = apparatus(chart, u, rate)
    v = evolve(launch, 2)
    translation = ports(v, 2, 4)
    x = cross(translation)
    assert abs(x) > 0.05 and abs(x) ** 2 > translation[0] * translation[1] - 1e-12
    p = float(np.angle(x) / 2)
    return dict(offset=u, translation=translation, cell=ports(v, 2, 3), p=p)


def compare(release, p, a):
    # No force in this separate calibration at the observed momentum.
    x = plane(p, a)
    b = release(x, 1)
    c = release(x, 2)
    return dict(
        launch=ports(x, 2, 3),
        arrival=ports(c, 2, 3),
        right=[float(abs(y[4]) ** 2) for y in (b, c)],
    )


def two_readings(banks, p):
    # The even-only launch normalizes to four. Equal amplitudes give 7/2.
    c2 = 4 * banks[2]["right"][0]
    imbalance = 0.5 - 3.5 * banks[0]["right"][0]
    if abs(imbalance) < 1e-12:
        raise ValueError("No coherent recoil signal")
    d = imbalance / np.hypot(c2, imbalance)
    return float(d), float(2 * np.sin(p) * c2 / imbalance)


def interval(record, eps):
    # Independent of the fitted Bloch axis. Exact preparation settings.
    contrast = abs(cross(record["translation"]))
    dp = np.arcsin(2 * np.sqrt(2) * eps / contrast) / 2
    phase = abs(record["p"])
    a = 4 * record["probes"][2]["right"][0]
    b = abs(0.5 - 3.5 * record["probes"][0]["right"][0])
    assert min(a - 4 * eps, b - 3.5 * eps, phase - dp, np.pi / 2 - phase - dp) > 0
    return [
        float(2 * np.sin(phase + t * dp) * (a + t * 4 * eps) / (b - t * 3.5 * eps))
        for t in (-1, 1)
    ]


def velocity(banks, p):
    # The three prepared unit Bloch directions give the three columns.
    rotation = np.column_stack([spin(b["arrival"], p) for b in banks])
    current = np.array(
        [(b["right"][1] - b["right"][0]) / sum(b["launch"][:2]) for b in banks]
    )
    np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=1e-12, rtol=0)
    assert abs(np.linalg.det(rotation) - 1) < 1e-12
    _, s, vh = np.linalg.svd(rotation - np.eye(3))
    assert s[-1] < 1e-12 and s[1] > 1
    axis = vh[-1]
    if axis[0] < 0:
        axis = -axis
    return float(axis @ current), axis, current


def interfere(release, vector):
    u = plane(0, PROBES[0])
    bank = []
    recovered = []
    for count in (0, 2):
        zsum = 0j
        samples = []
        for z in (1, -1, 1j, -1j):
            v = u + z * vector
            n = float(np.vdot(v, v).real)
            p = float(abs(release(v / np.sqrt(n), count)[2]) ** 2)
            zsum += z.conjugate() * n * p / 4
            samples.append([n, p])
        bank.append(samples)
        recovered.append(zsum)
    assert min(map(abs, recovered)) > 0.05
    value = recovered[1] / recovered[0]
    assert abs(abs(value) - 1) < 1e-12
    return dict(probes=bank, relative_phase=float(-np.angle(value)))


def predicted(mass, p):
    angle = np.arctan(2 / mass)
    return float(2 * angle - 2 * np.arcsin(np.sin(angle) * np.cos(p)))


def case(chart, u, rate=RATE):
    record = impulse(chart, u, rate)
    p = record["p"]
    free = apparatus(chart, 0, rate)
    banks = [compare(free, p, a) for a in PROBES]
    v, axis, j = velocity(banks, p)
    # Test both inferred waves on fresh copies. Fix the positive x pole.
    report = []
    for sign in (1, -1):
        x, y, z = sign * axis
        a = np.array([1 + z, x + 1j * y])
        if np.linalg.norm(a) < 1e-8:
            a = np.array([0, 1])
        b = compare(free, p, a)
        observed = (b["right"][1] - b["right"][0]) / sum(b["launch"][:2])
        np.testing.assert_allclose(
            spin(b["arrival"], p), sign * axis, atol=1e-12, rtol=0
        )
        assert abs(observed - sign * v) < 1e-12
        b["beat"] = interfere(free, plane(p, a))
        report.append(b)
    final = spin(record["cell"], p)
    x, y, z = final
    post = compare(free, p, np.array([1 + z, x + 1j * y]))
    response = float(j @ final)
    assert (
        abs(response - (post["right"][1] - post["right"][0]) / sum(post["launch"][:2]))
        < 1e-12
    )
    d, mass = two_readings(banks, p)
    assert abs(d - v) < 1e-12
    assert abs(axis[2] - d) < 1e-12 and abs(axis[1]) < 1e-12
    assert abs(predicted(mass, p) - report[0]["beat"]["relative_phase"]) < 1e-12
    return dict(
        **record,
        probes=banks,
        axis=axis.tolist(),
        mode_checks=report,
        mode_velocity=v,
        mode_weight=float((1 + axis @ final) / 2),
        post=post,
        post_current=response,
        inertia=float(mass),
    )


def read(mounted=False):
    chart = wiring(mounted)
    g, chi, digest = calibration()
    results = [case(chart, u) for u in (1, -1, 2, -2, 3, -3)]
    for r in results:
        assert abs(r["p"] + 16 * chi * r["offset"]) < 1e-12
        assert abs(r["inertia"] - 2 / np.tan(g)) < 1e-12
    # Estimate from the single +1 pulse only. Predict the other five and
    # the independent rest comparison, including its oriented complex phase.
    m = results[0]["inertia"]
    for r in results:
        r["interval_at_1e-5"] = interval(r, 1e-5)
    for r in results[1:]:
        p = -16 * chi * r["offset"]
        v = 2 * np.sin(p) / np.hypot(m, 2 * np.sin(p))
        assert abs(r["mode_velocity"] - v) < 1e-12
        assert (
            abs(r["mode_checks"][0]["beat"]["relative_phase"] - predicted(m, p)) < 1e-12
        )
    rest = interfere(apparatus(chart, 0), plane(0, np.array([1, -1])))
    assert (
        abs(np.exp(-1j * rest["relative_phase"]) - np.exp(-4j * np.arctan(2 / m)))
        < 1e-12
    )
    return dict(
        **chart,
        calibration_sha256=digest,
        trials=results,
        zero=impulse(chart, 0),
        stationary=rest,
        control=case(chart, 1, np.pi / 6),
    )


if __name__ == "__main__":
    cli(read, __file__)
