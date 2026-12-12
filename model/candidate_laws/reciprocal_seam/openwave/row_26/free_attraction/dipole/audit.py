"""Check the four-hub chamber and marked-light readings by different numerical routes.

Read only the archive and the two result files from the source study.
Reuse the independently labeled release generator, not the detector or field solver.
"""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, lsmr
from scipy.special import roots_legendre

from ....receipts import matches
from .release import EDGES, material, swaps, CHARGE_THIRDS

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[3] / "runs"
INPUT = HERE.parents[2] / "experiments/star_source"


def wiring():
    raw = (RUNS / "manifest.json").read_bytes()
    register = json.loads(raw)
    record = next(
        r for r in register["runs"] if r["seed"] == 2026120113 and r["level"] == 4
    )
    path = RUNS / record["archive"]
    assert sha256(path.read_bytes()).hexdigest() == record["archive_sha256"]
    with np.load(path, allow_pickle=False) as data:
        adj = data["neighbors"].astype(int)
        rows = data["primary_rows"].astype(int)
        reverse = data["reverse"].astype(int)
    vote = rows[:, 7, None] & (1 << np.arange(3))
    admitted = (vote != 0) & (vote[adj, reverse] != 0)
    assert np.array_equal(admitted, (rows[:, 4:7] >> 4) != 3)
    return adj, admitted, sha256(raw).hexdigest()


def network(adj, mask):
    edges = [(a, int(b)) for a in range(len(adj)) for b in adj[a][mask[a]] if a < b]
    graph = nx.Graph()
    graph.add_nodes_from(range(len(adj)))
    graph.add_edges_from(edges)
    return graph


def candidates(adj, mask, compare, full):
    complete = network(adj, np.ones_like(mask))
    enrolled = network(adj, mask)
    origin = next(i for i in [255, *map(int, adj[255])] if enrolled.degree(i) == 3)
    distance = nx.single_source_shortest_path_length(enrolled, origin)
    far = max((d, k) for k, d in distance.items() if enrolled.degree(k) == 3)[1]

    def friend(k):
        dist = nx.single_source_shortest_path_length(complete, k)
        return min(
            (v, k) for k, v in dist.items() if v >= 3 and enrolled.degree(k) == 3
        )[1]

    assert [origin, friend(origin), far, friend(far)] == compare["hubs"]
    rot = np.exp(2j * np.pi / 3)
    # Unit complex bearings. Their common rotation is arbitrary.
    bearing = {origin: 1 + 0j}
    pos = {origin: 0j}
    for a, d in nx.single_source_shortest_path_length(
        complete, origin, cutoff=15
    ).items():
        for j, b in enumerate(adj[a]):
            direction = bearing[a] * rot**j
            at = pos[a] + direction / np.sqrt(3)
            back = list(adj[b]).index(a)
            if b in pos:
                assert abs(at - pos[b]) < 1e-11
            pos[b] = at
            bearing[b] = -direction / rot**back
    mid = (pos[origin] + pos[friend(origin)]) / 2
    claimed = {int(i) for k in compare["hubs"] for i in (k, *adj[k])}
    clean = {}
    for a in sorted(pos):
        tree = [a, *map(int, adj[a])]
        for home in tree[:4]:
            if not full and not mask[home].all():
                break
        else:
            tree.extend([int(i) for b in list(tree[1:]) for i in adj[b] if i != a])
            if (
                len(set(tree)) != 10
                or claimed.intersection(tree)
                or not set(tree) <= pos.keys()
            ):
                continue
            r = abs(pos[a] - mid)
            if r < 2 - 1e-9:
                continue
            offset = np.array(
                [(pos[i] - pos[a]) * np.conj(mid - pos[a]) / r for i in tree]
            )
            clean[int(a)] = (tree, r, np.column_stack([offset.real, offset.imag]))
    return enrolled, clean


def hodge(adj, graph, hubs):
    """Solve directly for minimum-norm seam readings, without voltage unknowns."""
    edges = [tuple(sorted(e)) for e in graph.edges]
    incidence = coo_matrix(
        (
            np.tile([1.0, -1.0], len(edges)),
            (np.asarray(edges).ravel(), np.arange(len(edges)).repeat(2)),
        ),
        shape=(len(adj), len(edges)),
    ).tocsr()
    fields, electric, parity = [], [], []
    for plus in combinations(hubs, 2):
        stocks = np.full(len(adj), 4)
        for hub in hubs:
            if hub in plus:
                stocks[adj[hub]] = [1, 2, 3]
            else:
                stocks[hub] = 5
        rho = np.asarray(CHARGE_THIRDS)[stocks]
        assert sum(rho) == 0
        f = lsmr(incidence, rho, atol=1e-15, btol=1e-15, maxiter=4000)[0]
        assert np.max(abs(incidence @ f - rho)) < 1e-10
        electric.append(float(f @ f / 18))
        parity.append(sum(int(stocks[a] != stocks[b]) for a, b in edges) / 2)
        fields.append(f)
    f = np.asarray(fields)
    index = {e: i for i, e in enumerate(edges)}

    def lookup(a, b):
        return (1 if a < b else -1) * f[:, index[min(a, b), max(a, b)]]

    return lookup, np.array(electric), np.array(parity)


def actuator():
    """Reconstruct kinetic curvatures via the unperturbed spectral equation."""
    h = material(4, np.zeros(9))
    # A sparse solve local to the reported split, independent of the dense basis.
    e, u = eigsh(
        h, k=2, sigma=1.2003, v0=np.random.default_rng(20261212).normal(size=h.shape[0])
    )
    assert np.ptp(e) < 1e-9 and np.max(abs(h @ u - u * e)) < 1e-9
    tags, f, _, _ = swaps(4)
    y = np.column_stack(((tags != 4) / 4, np.asarray(CHARGE_THIRDS)[tags]))

    def response(pos, flux):
        coords = y @ np.kron(np.eye(2), pos)
        w = (f @ flux.T) / 9
        out = []
        for work in w.T:
            energy, member = np.linalg.eigh(u.T @ (work[:, None] * u))
            v = u @ member[:, 0]
            observables = np.column_stack([coords, work]) * v[:, None]
            # Curvature of a phase impulse applied to the stationary line.
            gram = 2 * observables.T @ (h @ observables - e[0] * observables)
            chi = gram[:2, 2:4] @ np.linalg.inv(gram[2:4, 2:4])
            centre = np.hstack((np.eye(2), -chi))
            accel = -centre @ gram[:4, 4]
            mobility = centre @ gram[:4, :4] @ centre.T
            force = np.linalg.solve(mobility, accel)
            out.append([accel[0], accel[1], -gram[0, 4], force[0], energy[0]])
        return np.asarray(out)

    return response


def compare_chart(adj, vote, data, tag, response):
    graph, probes = candidates(adj, vote, data, tag == "full")
    # The full control retains the original source positions and development.
    if tag == "full":
        graph = network(adj, np.ones_like(vote))
    reading = data[tag]
    by_home = {r["home"]: r for r in reading["rows"]}
    assert set(probes) == set(by_home)
    field, electric, parity = hodge(adj, graph, data["hubs"])
    assert np.max(abs(electric - reading["electric_energy"])) < 1e-9
    ledger = electric + parity
    pair_energy = ((ledger + ledger[::-1]) / 2)[:3]
    assert np.max(abs(pair_energy - reading["matched"]["source_ledger"])) < 1e-9
    x = (pair_energy[2] - pair_energy[1]) / (pair_energy[0] - pair_energy[1])
    errors, contrasts, robust = [], [], []
    for home, (tree, radius, pos) in probes.items():
        row = by_home[home]
        assert abs(row["r"] - radius) < 1e-10
        incident = np.array([field(tree[i], tree[j]) for i, j in EDGES]).T
        y = response(pos, incident)
        pair = ((y + y[::-1]) / 2)[:3]
        contrasts.append(x * pair[0, 0] + (1 - x) * pair[1, 0] - pair[2, 0])
        robust.append(np.all(pair[0, 0] > pair[1:, 0]))
        delta = pair[0] - pair[1:].mean(axis=0)
        expected = [
            row[s] for s in ("calibrated", "transverse", "raw", "force", "work")
        ]
        errors.append(float(np.max(abs(delta - expected))))
    assert max(errors) < 1e-9
    extreme = int(np.argmax(np.abs(contrasts)))
    assert (
        list(probes)[extreme] == reading["matched"]["largest_absolute_difference_home"]
    )
    assert (
        abs(contrasts[extreme] - reading["matched"]["largest_signed_difference"])
        < 1e-10
    )
    return dict(
        receivers=len(probes),
        robust=int(sum(robust)),
        largest_ledger_site=list(probes)[extreme],
        switched_response=round(float(contrasts[extreme]), 10),
    ), probes


def optical(adj, vote, home, probes, predicted):
    """Build native dart orbits independently, then merge across absent contacts."""
    graph = network(adj, vote)
    component = nx.node_connected_component(graph, home)
    edges = [tuple(sorted(e)) for e in graph.edges if e[0] in component]
    index = {e: i for i, e in enumerate(edges)}
    orbit = nx.Graph()
    for a in range(len(adj)):
        for b in adj[a]:
            slot = list(adj[b]).index(a)
            orbit.add_edge((a, b), (b, adj[b, (slot + 1) % 3]))
            if (min(a, b), max(a, b)) not in index:
                orbit.add_edge((a, b), (b, a))
    faces = list(nx.connected_components(orbit))
    C = np.zeros((len(edges), len(faces)), dtype=np.int8)
    for j, darts in enumerate(faces):
        for a, b in darts:
            link = index.get((min(a, b), max(a, b)))
            if link is not None:
                C[link, j] += 1 if a < b else -1
    area = np.array(list(map(len, faces))) / 6
    launch = np.any(C[[i for i, e in enumerate(edges) if home in e]], axis=0)
    assert launch.sum() == len(predicted["launch_faces"])
    field = C[:, launch].astype(float)
    previous = field.copy()
    stencil = coo_matrix(C).tocsr()
    taps = np.array(
        [
            [index[tuple(sorted((tree[a], tree[b])))] for a, b in EDGES]
            for tree, _, _ in probes.values()
        ]
    )
    readings = []
    for n in range(predicted["field_steps"] + 1):
        readings.append(np.max(abs(field[taps]), axis=(1, 2)))
        field, previous = (
            2 * field
            - previous
            - stencil @ ((stencil.T @ field) / (9 * area[:, None])),
            field,
        )
    amplitudes = np.asarray(readings)
    detected = amplitudes >= predicted["threshold"]
    histogram = {
        str(k): int(n) for k, n in Counter(np.argmax(detected, axis=0)).items()
    }
    assert (
        np.all(detected.any(axis=0))
        and histogram == predicted["first_resolved_by_step"]
    )
    assert int(detected.sum()) == predicted["pulse_readings_over_threshold"]
    assert abs(min(np.max(amplitudes, axis=0)) - predicted["weakest_peak"]) < 1e-9
    return dict(
        receivers=len(probes),
        touched_at_launch=int(detected[0].sum()),
        first_later=int((~detected[0]).sum()),
        resolved=int(detected.sum()),
    )


def continuation(printed):
    """A direct two-dimensional Green integral on the triangular sublattice.

    Unlike the source study's one-dimensional voltage drop, use two full
    Duffy triangles to regularize the zero mode and integrate each tip.
    """

    def reading(n, r):
        x, w = roots_legendre(n)
        a = (x[:, None] + 1) * np.pi / 2
        b = a * x[None, :]
        weights = a * w[:, None] * w[None, :] / (4 * np.pi)
        symbol = 4 * (
            np.sin(a / 2) ** 2 + np.sin(b / 2) ** 2 + np.sin((a - b) / 2) ** 2
        )

        def potential(i, j):
            first = np.sin((a * i + b * j) / 2) ** 2
            second = np.sin((b * i + a * j) / 2) ** 2
            return 18 * np.sum(weights * (first + second) / symbol)

        home = potential(r, 0)
        values = [
            home - (potential(i, j) + potential(i + 1, j) + potential(i, j + 1)) / 3
            for i, j in ((r, 0), (r - 1, 0), (r, -1))
        ]
        assert abs(sum(values)) < 1e-10
        return 8 / 18 * np.sqrt(np.dot(values, values) / 6)

    for row in printed["readings"]:
        r = row["radius"]
        if r > 32:
            continue
        measured = reading(112, r) - reading(112, r + 1)
        assert abs(measured - row["projected_inward_work"]) < 1e-11
    return [r["radius"] for r in printed["readings"] if r["radius"] <= 32]


def result():
    records = json.loads((INPUT / "readings.json").read_bytes())
    light = json.loads((INPUT / "light.json").read_bytes())
    adj, vote, digest = wiring()
    assert (
        digest == records["meta"]["manifest_sha256"] == light["meta"]["manifest_sha256"]
    )
    measure = actuator()
    main, probes = compare_chart(adj, vote, records, "registered", measure)
    pulse = optical(adj, vote, records["hubs"][0], probes, light)
    full, _ = compare_chart(adj, vote, records, "full", measure)
    return dict(
        manifest_sha256=digest,
        registered=main,
        full=full,
        pulse=pulse,
        projected_work_radii=continuation(records["regular"]),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    record = result()
    if args.verify:
        assert matches(HERE / "audit.json", record)
        print("Verified the balanced chamber and marked light with separate solvers.")
    else:
        print(json.dumps(record, indent=2))
