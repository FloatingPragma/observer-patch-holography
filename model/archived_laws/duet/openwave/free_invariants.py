"""Fixed observables of the free Duet lottery for one sign on L0."""

from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import copy_work, current, cut, encounter
from .loop import move
from .row_04 import mobile

RECEIPT = Path(__file__).with_suffix(".json")


def check(x, y):
    np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)


def opening(graph, sign):
    loads = np.ones(20, int)
    loads[0] += sign
    return d.ExponentialRepair(loads, *graph)


def algebra(mesh):
    """Real interval certificate on Hermitian matrices modulo the two blocks."""
    turns = current.frame()[0]
    for h in range(20):
        assert sorted(mesh.port[(mesh.pair == h).any(axis=1)]) == [0, 1, 5]
    u = turns[0, 1]
    rows = []
    for q in (1, 5):
        c = u @ turns[q, 1] @ turns[0, -1] @ turns[q, -1]
        # Flatten in row-major order. Remove diagonal variables 00 and 33.
        eye = np.eye(5, dtype=object)
        comm = np.kron(c, eye) - np.kron(eye, c.T)
        for row in comm:
            values = [row[6 * i] for i in (1, 2, 4)]
            for i in range(5):
                for j in range(i + 1, 5):
                    x, y = row[5 * i + j], row[5 * j + i]
                    values.extend((x + y, (x - y) * 1j))
            rows.extend(([x.real for x in values], [x.imag for x in values]))
    assert np.shape(rows) == (100, 23)
    current.certify_span(rows)
    return dict(local_commutators=[[0, 1], [0, 5]], pivots=23, remaining=2)


def walk(sim, path, sign, check_holds=False):
    edges = sim.mesh.pair
    peak = 0
    for i, j in zip(path[:-1], path[1:], strict=True):
        assert sim.load[i] == sign + 1 and sim.load[j] == 1
        if check_holds:
            # Every other edge is quiet. The sign must admit both choices.
            for index in np.flatnonzero((edges == i).any(axis=1)):
                assert min(min(sim.load_branch(index, b)[3:]) for b in (0, 1)) >= 6
        outcome = sim.apply(move(sim, i, j, sign))
        assert outcome["outcome"] == "odd" and sim.load[j] == 1 + sign
        peak = max(peak, int(sim.electric @ sim.electric))
    return peak


def routes(graph):
    mesh, div, cycles = graph
    signs = next(z for z in product((1, -1), repeat=12) if not np.any(cycles @ z))
    c = cycles * signs
    assert not np.any(div @ c) and not np.any(c.sum(axis=1))
    gaps = [str(cut.gap_check(m)) for m in (div @ div.T, c.T @ c)]
    limits = cut.funded_limit(20, 12, 2)
    assert limits["field_cost_upper"] == 66 and limits["spare_lower"] == 254
    links = {tuple(edge): i for i, edge in enumerate(mesh.pair.tolist())}
    neighbours = [[a + b - i for a, b in links if i in (a, b)] for i in range(20)]
    paths = {p[-1]: p for p in encounter.shortest_paths(neighbours, 0)}
    assert len(paths) == 19
    for path, sign in product(paths.values(), (1, -1)):
        sim = opening(graph, sign)
        walk(sim, path + path[-2::-1], sign, True)
        assert np.all(sim.reserve2 == 38) and not np.any(sim.electric)

    # Generate every possible nonblank stable closed field and then remove
    # it by actual allowed displacements. The initial price is 19 throughout.
    classification = copy_work.stable_circuits(graph)
    rings = (6 * np.eye(12, dtype=int) - c.T @ c) @ c.T
    assert len(np.unique(rings, axis=0)) == classification["signed_circuits"]
    assert not np.any(rings @ div.T) and abs(rings @ c).max() == 2
    lengths = []
    for ring, sign in product(rings, (1, -1)):
        forward = dict(
            (a, b) if ring[idx] * sign > 0 else (b, a)
            for (a, b), idx in links.items()
            if ring[idx]
        )
        assert len(forward) == 10
        route = (
            [0] if 0 in forward else [0, next(j for j in neighbours[0] if j in forward)]
        )
        for _ in range(10):
            route.append(forward[route[-1]])
        if route[-1] != 0:
            route.append(0)
        sim = opening(graph, sign)
        assert walk(sim, route[::-1], sign) <= 11
        assert np.array_equal(sim.electric, ring) and sim.load[0] == 1 + sign
        assert walk(sim, route, sign) <= 11
        assert np.all(sim.reserve2 == 38) and not np.any(sim.electric)
        lengths.append(len(route) - 1)
    return dict(
        gap_pivots=gaps,
        stabilized=limits,
        single_visits=2 * len(paths),
        erasures={str(k): lengths.count(k) for k in (10, 12)},
    )


def detector(graph):
    """An all-upper opening. Test a rival total counting upper singles."""
    sim = opening(graph, 1)
    sim.hands[:] = np.eye(5)[4]
    loss = 0.0
    rates = []
    for j in (1, 4, 6):
        op = move(sim, 0, j, 1)
        branches, row = pair_branches(sim, op)
        assert row["outcome"] == "odd"
        ray = np.kron(*sim.hands[[0, j]])
        mixed = sum(
            np.linalg.norm(k @ ray) ** 2
            for key, k in branches.items()
            if len(key) == 4 and key[-1] in (0, 3)
        )
        assert mixed > 0
        loss += float(mixed) * d.OFFER_WEIGHTS[0] / 60 / 2
        _, answers = deepcopy(sim).compare(op, Branch((0, 0, 2, 0)))
        check(
            mixed,
            np.prod([r["probabilities"][0] for r in answers[:2]])
            * sum(answers[-1]["probabilities"][i] for i in (0, 3)),
        )
        rates.append(float(mixed))
    for i in range(20):
        ray = d.basis(i)[:, 0]
        check(np.linalg.norm(ray[3:]) ** 2, 0.5)
        check(np.linalg.norm(ray[:3]) ** 2, 0.5)
    return dict(mixing_given_setting=rates, mean_upper_singles_lost=loss)


def observations(graph):
    """Read existing holder answers, and forecast a separately prepared mixture."""
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    data = json.loads(raw)
    ref = json.loads(mobile.RECEIPT.read_text())
    assert sha256(raw).hexdigest() == ref["archive_sha256"]
    observed = {}
    for name in ("D", "T", "D_loss"):
        run = mobile.read(graph, data[name])
        assert same(run, ref["runs"][name])
        observed[name] = {
            label: [run[label]["verdict"], *run[label]["last_local_record"]]
            for label in ("even", "odd")
        }
    high = exp((d.GAMMA - 19) * d.BETA)
    low = exp(-19 * d.BETA)
    sim = opening(graph, 1)
    sim.hands[0] = (np.eye(5)[0] + np.eye(5)[3]) / np.sqrt(2)
    weights = []
    for i in (0, 1):
        trial = deepcopy(sim)
        _, reports = trial.compare(event(trial, (0, 6), 0, "reserve"), Branch((i, 1)))
        mass = reports[0]["probabilities"][i]
        posterior = float(np.linalg.norm(trial.hands[0, 3:]) ** 2)
        check(
            posterior, high / (high + low) if not i else (1 - high) / (2 - high - low)
        )
        weights.append(dict(probability=mass, upper=posterior))
    check(sum(x["probability"] * x["upper"] for x in weights), 0.5)
    return dict(
        archive_sha256=ref["archive_sha256"],
        panels=observed,
        forecast_ready_wait=weights,
        per_panel_error=ref["per_panel_wrong_bound"],
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    assert d.INITIAL2 == 38 and d.MINIMUM2 == 6 and min(d.OFFER_WEIGHTS) > 0
    return dict(
        algebra=algebra(graph[0]),
        routes=routes(graph),
        detector=detector(graph),
        observations=observations(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Free observable certificate changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
