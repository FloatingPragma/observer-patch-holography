"""Unselected Level 4 material histograms after two signed circulating pulses.

The source information used by this reader is the magnetic flux after the
last field step. The checker uses no integrated electric history and no
estimate of an initial force. Run as a module with --verify for a full
replay, or without that option to print the receipt.
"""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import factorial, fsum, sqrt
from pathlib import Path

import numpy as np
import networkx as nx
from scipy.sparse.linalg import spsolve

from ...receipts import matches
from ...row_26.vacuum_release.boundary import HEIGHT, KAPPA, TAGS
from ...row_26.vacuum_release.cone.histogram import surveyed
from ...row_26.vacuum_release.sphere import SEED, Survey, Vacuum, history
from ....electric import swap_term

HERE = Path(__file__).resolve().parent
PACKET = (57, 62, 50, 5, 13, 10)
PARKED = (3583, 3582, 3579)
DONOR = 3343
BALANCE = (3331, 3330, 3329)
ORDER = 7
EXPOSURE = 1 / 32


def circuit(chart, f):
    """Realize one signed three-third displacement by a returning lower."""
    to = {}
    for e, d in chart.curl[f].items():
        i, j = chart.seams[e]
        if d < 0:
            i, j = j, i
        to[i] = j
    first = min(to)
    stocks = {i: 4 for i in to}
    stocks[first] = 5
    start = stocks.copy()
    field = np.zeros(len(chart.seams))
    path = [first]
    for _ in range(len(to)):
        i = path[-1]
        j = to[i]
        m = swap_term(stocks[i], stocks[j])
        stocks[i], stocks[j] = m.left, m.right
        field[chart.index[tuple(sorted((i, j)))]] = m.flux * (1 if i < j else -1)
        path.append(j)
    assert path[-1] == first and len(set(path)) == len(to) and stocks == start
    assert all(field[e] == 3 * d for e, d in chart.curl[f].items())
    return path, field


def booked(chart, tours, shifts):
    """Bring the same distant weak lower, go round, reverse the approach.

    Three distant colours balance the driver. Keep its static minimum
    Gauss field through the comparisons. Only changes are returned, as
    its curl is zero. Do not advance the field between bookings.
    """
    graph = nx.Graph(chart.seams)
    graph.remove_nodes_from(BALANCE + PARKED)
    routes = [nx.shortest_path(graph, DONOR, tour[0]) for tour in tours]
    initial = np.full(len(chart.owners), 4)
    initial[DONOR] = 5
    initial[list(BALANCE)] = (1, 2, 3)
    for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        stock = initial.copy()
        increment = np.zeros(len(chart.seams))
        for route, tour, direction in zip(routes, tours, (a, b), strict=True):
            walk = route[:-1] + tour[::direction] + route[-2::-1]
            for i, j in zip(walk, walk[1:]):
                assert stock[i] == 5 and stock[j] == 4
                step = swap_term(int(stock[i]), int(stock[j]))
                stock[i], stock[j] = step.left, step.right
                increment[chart.index[tuple(sorted((i, j)))]] += step.flux * (
                    1 if i < j else -1
                )
            assert np.array_equal(stock, initial)
        assert np.array_equal(increment, a * shifts[0] + b * shifts[1])
    return dict(lower=DONOR, colours=BALANCE, approaches=routes)


def pose(c, phi, pin=0):
    """Solve for the divergence-free phase gradient using only final flux."""
    keep = np.arange(c.shape[1]) != pin
    t = c[:, keep]
    g = t @ spsolve((t.T @ t).tocsc(), phi[keep])
    assert np.max(abs(c.T @ g - phi)) < 1e-12
    return g


def backgrounds(chart, c, A):
    (path0, x), (path1, y) = [circuit(chart, i) for i in (1, 289)]
    assert set(path0).isdisjoint(path1) and x @ y == 0
    setup = booked(chart, (path0, path1), (x, y))
    E = np.column_stack((x, y))
    phi = np.zeros((chart.faces, 2))
    phases = [np.zeros(len(E))]
    names = [(0, 0)]
    for n in range(1, 13):
        phi -= c.T @ E / 3
        E += c @ (phi / A[:, None]) / 3
        if n in (10, 12):
            g = pose(c, phi)
            assert np.max(abs(g - pose(c, phi, 289))) < 1e-12
            for s in (1, -1):
                names.append((n, s))
                phases.append(g[:, 0] + s * g[:, 1])
    return [path0, path1], setup, names, np.array(phases).T


def paths(vac, packet=PACKET):
    """Real hop multiplicities before applying the complex clock factors."""
    leaves = defaultdict(lambda: defaultdict(lambda: np.zeros(ORDER + 1)))
    active = {(v, ()): 1 for v in packet}
    for n in range(ORDER + 1):
        after = defaultdict(int)
        for (v, path), m in active.items():
            remote = PARKED + BALANCE + (DONOR,)
            assert vac.graph.degree(v) == 3 and v not in remote
            assert not set(vac.graph[v]).intersection(remote)
            leaves[v][path][n] += m
            if n < ORDER:
                for w in vac.graph[v]:
                    after[w, history(path, v, w)] += m
        active = after
        assert (
            sum(int(c[n]) for group in leaves.values() for c in group.values())
            == len(packet) * 3**n
        )
    return leaves


def shifts(vac, leaves, heights, phase, t=EXPOSURE):
    # a0, a1 and a2 are retained only for comparison with the two finite
    # exposures. All three test records use the complete field overlap.
    def coeff(time):
        return np.array(
            [(0.5j * time) ** n / factorial(n) / sqrt(6) for n in range(ORDER + 1)]
        )

    basis = np.array([coeff(t), coeff(t / 2), *np.diag(coeff(1))[:3]]).T
    result = defaultdict(lambda: defaultdict(list))
    for v, histories in leaves.items():
        amp = np.array(list(histories.values())) @ basis
        z = np.zeros((len(histories), vac.modes.shape[1]))
        angle = np.zeros((len(histories), phase.shape[1]))
        for j, path in enumerate(histories):
            for edge, m in path:
                z[j] += m * vac.kick(*edge)
                angle[j] += m * phase[vac.chart.index[edge]]
        gram = z @ z.T
        d = np.diag(gram)
        d2 = d[:, None] + d - 2 * gram
        for q in TAGS:
            overlap = np.exp(-q * q * d2 / (4 * KAPPA))
            for i, phi in enumerate((q * angle / KAPPA).T):
                interference = overlap * np.cos(phi[:, None] - phi)
                obs = amp.conj().T @ interference @ amp
                full, half = np.diag(obs)[:2].real
                # Independent global sign mixture with each trajectory
                # rephased before the probability is formed.
                arms = np.exp(1j * phi[:, None] * np.array([1, -1])) * amp[:, :1]
                probabilities = np.diag(arms.conj().T @ overlap @ arms).real
                assert (
                    min(probabilities) >= -1e-14
                    and abs(probabilities.mean() - full) < 1e-13
                )
                second = 2 * (obs[3, 3].real + 2 * obs[2, 4].real)
                first = 2 * obs[2, 3].real
                assert abs(first) < 1e-12
                delta = 12 - heights[v]
                result[i, q][delta].append((full, half, second, *probabilities))
    reduced = {}
    for key, h in result.items():
        bank = {
            d: np.array([fsum(x) for x in zip(*terms, strict=True)])
            for d, terms in sorted(h.items())
        }
        norm = sum(bank.values())
        assert np.max(abs(norm - np.array([1, 1, 0, 1, 1]))) < 2e-13
        dx = [HEIGHT * fsum(d * v[k] for d, v in bank.items()) / 3 for k in range(5)]
        a = 2 * dx[0] / t**2
        b = 8 * dx[1] / t**2
        reduced[key] = dict(
            shift=dx[0],
            half_shift=dx[1],
            arm_shifts=dx[3:],
            inferred=a,
            extrapolated=(4 * b - a) / 3,
            initial=dx[2],
            probabilities={str(k): v[0] for k, v in bank.items()},
        )
    return reduced


def clean(v):
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, float):
        return float(f"{v:.10g}")
    if isinstance(v, np.integer):
        return int(v)
    return v


def run():
    s = Survey(4)
    assert set(PACKET) == {v for v in s.faces if 9 in s.faces[v]}
    heights = surveyed(s)
    for v in PACKET:
        assert 3 * heights[v] == sum(heights[w] for w in s.g[v])
    assert sum(heights[v] for v in PACKET) == 72
    vac = Vacuum(s.full)
    routes, setup, names, phase = backgrounds(s.full, vac.c, vac.a)
    leaves = paths(vac)
    result = shifts(vac, leaves, heights, phase)
    arms = [
        dict(steps=n, relative_sign=j, readings={str(q): result[i, q] for q in TAGS})
        for i, (n, j) in enumerate(names)
    ]
    contrast = []
    for n in (10, 12):
        a, b = [names.index((n, j)) for j in (1, -1)]
        contrast.append(
            dict(
                steps=n,
                plus_minus={
                    str(q): {
                        k: result[a, q][k] - result[b, q][k]
                        for k in (
                            "shift",
                            "half_shift",
                            "inferred",
                            "extrapolated",
                            "initial",
                        )
                    }
                    for q in TAGS
                },
            )
        )
    rem = (1.5 * EXPOSURE) ** (ORDER + 1) / factorial(ORDER + 1)
    manifest = (HERE.parents[2] / "runs/manifest.json").read_bytes()
    info = json.loads(manifest)
    assert info["release"] == "20261203-electric-seams-v1"
    archive = next(x for x in info["runs"] if x["seed"] == SEED and x["level"] == 4)
    return clean(
        dict(
            release=info["release"],
            manifest_sha256=sha256(manifest).hexdigest(),
            archive_sha256=archive["archive_sha256"],
            seed=SEED,
            level=4,
            packet=PACKET,
            far=PARKED,
            loops=routes,
            preparation=setup,
            order=ORDER,
            exposure=EXPOSURE,
            face=9,
            histories=sum(map(len, leaves.values())),
            shift_truncation=3 * HEIGHT * s.k * (2 + rem) * rem,
            contrast=contrast,
            arms=arms,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable the replay checks.")
    out = run()
    if args.verify:
        assert matches(HERE / "histogram.json", out)
        print("Replayed all signed-pulse releases.")
    else:
        print(json.dumps(out, indent=2, allow_nan=False))
