"""Check late pulses, single charge writes and the work seen in the slow group."""

import json

import numpy as np

from ..joint_price import bath
from . import clock, solid, survey


def edges_of(ports):
    pairs = []
    for a, b in bath.LINKS:
        edge, = set(ports[a]) & set(ports[b])
        pairs.append(edge)
    return pairs


def deadlines(graph, modes, fixture):
    """Compare two response apertures with matched stops on both charged sources."""
    receivers = [(1192, 1195), (1205, 1213)]
    sensors = []
    for a, b in receivers:
        edge, = set(graph.ports[a]) & set(graph.ports[b])
        sensors.append(edge)
    sources = edges_of(graph.ports)
    midpoints = abs(graph.edges) @ modes[:, :3]/2
    distances = np.linalg.norm(midpoints[sources, None]-midpoints[sensors], axis=-1)
    curl, area = fixture
    field = np.zeros((curl.shape[0], 2))
    field[sources, (0, 1)] = 1.
    flux = np.zeros((curl.shape[1], 2))
    observations = []
    for _ in range(2):
        flux -= bath.H*(curl.T @ field)
        field += bath.H*(curl @ (flux/area[:, None]))
        observations.append(field[sensors].T.tolist())
    return dict(receivers=receivers, lengths=distances.tolist(), signals=observations)


def match(library, row, precision):
    """Match one pulse of known absolute strength with unknown polarity."""
    direct = abs(library-row).max(axis=1)
    reverse = abs(library+row).max(axis=1)
    distances = np.minimum(direct, reverse)
    candidates = np.flatnonzero(distances <= precision)
    if len(candidates) != 1:
        raise ValueError("No unique pulse identification")
    i = int(candidates[0])
    return i, (1 if direct[i] < reverse[i] else -1), float(np.partition(distances, 1)[1])


def pulse_work(zero, first, available, target):
    """Infer the principal price of the projected displacement from filtered reports."""
    shape, step = clock.decode(zero, first, available, target, 3)
    cosines, axes = np.linalg.eigh(step)
    if min(cosines) <= 0 or max(cosines) >= 1:
        raise ValueError("Unresolved frequency")
    theta = np.arccos(cosines)
    projection = (shape @ axes)**2/(2-2*cosines)
    return bath.CHI*bath.J**2*(projection @ (theta/np.sin(theta)))


def bank(graph, modes, links, readings, path):
    zero, first, late = readings
    rows = survey.dimensions(graph.ports, path)
    available = [links.index(i) for i in rows[1]]
    target = [i for i in range(len(links)) if i not in available]
    errors = []
    for rank in (2, 3):
        predicted = clock.predict(zero, first, available, target, rank)
        errors.append([float(np.max(abs(p-a[np.ix_(target, target)])))
                       for p, a in zip(predicted, (zero, late), strict=True)])
    singular = [np.linalg.eigvalsh(graph.drop[r, :][:, r].toarray()) for r in rows]
    basis = graph.edges @ modes[:, :3]/3
    library = basis @ basis[rows[1]].T
    pair = edges_of(graph.ports)
    tests = [links.index(i) for i in pair]
    signs = [(1 if a < b else -1)*(1-2*side)
             for side, (a, b) in enumerate(bath.LINKS)]
    matches = [match(library, sign*zero[i, available], 1e-10)
               for i, sign in zip(tests, signs, strict=True)]
    return dict(homes=path[:3], raw_ranks=[int(sum(d > 1e-10)) for d in singular],
                raw_floors=[float(min(d[d > 1e-10])) for d in singular],
                slow_floor=float(np.linalg.eigvalsh(zero[np.ix_(available, available)])[-3]),
                rank_errors=errors, matches=matches,
                work=pulse_work(zero, first, available, tests).tolist())


def compare():
    data, fixture = survey.acquire()
    graph = survey.reconstruct(data)
    cert = solid.bands(graph)
    values, modes = solid.solve(graph)
    angles = 2*np.arcsin(np.sqrt(values)/6)
    paths = bath.source.ARM
    links = [i for path in paths for i in survey.dimensions(data.ports, path)[-1]]
    series = clock.pulses(fixture, links)
    readings = clock.filtered(series)
    banks = [bank(graph, modes, links, readings, path) for path in paths]
    errors = []
    for n in (2, 3, 4):
        rows = graph.edges[links] @ modes[:, :n]/3
        errors.append([float(abs((rows*np.cos(lag*angles[:n])) @ rows.T-trial).max())
                       for lag, trial in zip((0, 1, clock.LAG), readings, strict=True)])
    basis = graph.edges @ modes[:, :3]/3
    cycles = graph.edges.T @ basis
    incident = {j for i in edges_of(data.ports) for j in graph.edges[i, :].nonzero()[1]}
    return dict(manifest_sha256=bath.source.waves.step.PIN, active=graph.edges.nnz//2,
                frequencies=angles.tolist(), slow_counts=cert,
                surface=solid.volume(graph, values, modes),
                stops=len(series)-1, window_error=clock.allowance(), errors=errors,
                least_cycle=min(float(np.linalg.norm(cycles[j])) for j in incident),
                deadlines=deadlines(graph, modes, fixture), banks=banks)


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
