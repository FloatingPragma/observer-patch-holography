"""Two moving lowers on one Level 4 guide. Read a connected phase from signs."""

from itertools import combinations, pairwise

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ... import source
from ...dynamics import Sector
from ..rest_reference import refraction, step
from .edge import saved

N = 22
SITES = step.SITES[:N]
ACTIVE = [0, 5, 7, 12, 18, 20]
FEEDS = [[4162, 4174], [4169, 4174], [3884, 3887], [3873, 3884, 3887]]


def wiring(mounted):
    chart = step.wire(mounted)
    with np.load(source.RUNS / "level4-seed2026120113.npz") as archive:
        ports, _ = source.native_inputs(
            archive["neighbors"], archive["reverse"], archive["primary_rows"]
        )
    grid = nx.Graph(sorted((i, int(j)) for i, p in enumerate(ports) for _, j in p))
    grid.remove_edges_from(list(pairwise(step.SITES)))
    bypass = nx.shortest_path(grid, SITES[-1], SITES[0])
    assert all(grid.has_edge(i, j) for path in FEEDS for i, j in pairwise(path))
    held = dict(chart["held"])
    assert not (set(held) | set(step.SITES)).intersection(path[0] for path in FEEDS)
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        holders=SITES,
        priorities=chart["priorities"][: N - 1],
        feeds=FEEDS,
        bypass=bypass,
    )


def prepare(chart, offset):
    # At (0,N-1) all active cuts read offset. Keep the other 178 sites held.
    labels = dict.fromkeys(SITES, 1)
    labels[SITES[0]] = labels[SITES[-1]] = 5
    edges = list(pairwise(SITES))
    order = sorted(range(N - 1), key=chart["priorities"].__getitem__)
    law = Sector([edges[k] for k in order], labels, [offset] * (N - 1))
    assert sorted(order[k] for k in law.layers[0]) == ACTIVE
    pair = {}
    for i, (word, flux) in enumerate(zip(law.words, law.fluxes, strict=True)):
        a, b = sorted(
            SITES.index(j) for j, w in zip(law.owners, word, strict=True) if w == 5
        )
        pair[a, b] = i
        assert list(flux) == [offset + 4 * (int(j < a) - int(j >= b)) for j in order]
    assert len(pair) == N * (N - 1) // 2
    return law, pair


def detector(pair, advance, u, v, b, d, mark=0.0):
    # Mix alternatives u and v. The companion lower takes b or d.
    def where(i, j, hop=0):
        return pair[tuple(sorted((i + hop, j + hop)))]

    def measure(group):
        records = []
        for z in (1, 1j):
            x = np.zeros(len(pair), complex)
            for j in group:
                x[where(u, j)] = 1
                x[where(v, j)] = z * (np.exp(1j * mark) if j == d else 1)
            x /= np.linalg.norm(x)
            y = advance @ x
            bins = np.zeros(2)
            for j in group:
                left, right = y[where(u, j, 1)], y[where(v, j, 1)]
                bins += np.abs([left + right, left - right]) ** 2 / 2
            records.append(bins.tolist())
        return records

    return dict(
        arms=[u, v, b, d],
        first=measure([b]),
        second=measure([d]),
        joint=measure([b, d]),
    )


def fringe(ports):
    real, minus_imag = np.subtract(*np.asarray(ports).T)
    return complex(real, -minus_imag)


def decode(record):
    x, y, z = (fringe(record[k]) for k in ("first", "second", "joint"))
    if min(abs(x), abs(y)) < 1e-8:
        raise ValueError("Unresolved paired transfer")
    return dict(
        wrapped=float(-np.angle(x.conjugate() * y)),
        signed_mean=[z.real, z.imag],
        strength=[abs(x), abs(y)],
        visibility=2 * abs(z) / (abs(x) + abs(y)),
    )


def infer(angle, length, ceiling=0.012):
    # Fix the same lift on every setting before comparing inferred prices.
    if 32 * length * ceiling >= 2 * np.pi - 0.5:
        raise ValueError("Multiple possible phase lifts")
    turns = int(angle < -0.5)
    return (angle + 2 * np.pi * turns) / (32 * length), turns


def flight(chart, g, chi):
    law, pair = prepare(chart, 0)
    v = law.launch() * 0
    v[pair[0, 20]] = 1
    support = v.real > 0
    loc = np.array(sorted(pair, key=pair.get))
    for _ in range(4):
        for layer in law.layers:
            for k in layer:
                support |= support[law.swaps[k]]
    limits = [int(loc[support, 0].max()), int(loc[support, 1].min())]
    assert limits == [10, 14]
    both = law.evolve(20, v)

    def alone(j, u):
        labels = dict.fromkeys(SITES, 1)
        labels[SITES[0]] = 5
        single = Sector(law.edges, labels, [u - 2] * (N - 1))
        sites = [SITES.index(single.owners[w.index(5)]) for w in single.words]
        x = single.launch() * 0
        x[sites.index(j)] = 1
        return single.evolve(20, x)[np.argsort(sites)]

    left, right = alone(0, 2), alone(20, -2)
    np.testing.assert_allclose(
        both, left[loc[:, 0]] * right[loc[:, 1]], atol=1e-13, rtol=0
    )
    # Use only the measured coefficients and matched clock to forecast a sharp return.
    u = np.eye(N, dtype=complex)
    for layer in law.layers:
        h = np.diag(16 * chi * np.arange(N))
        for k in layer:
            i = SITES.index(law.edges[k][0])
            h[i : i + 2, i : i + 2] += g * np.array([[1, -1], [-1, 1]])
        u = expm(-1j * h) @ u
    return dict(
        counts=20,
        locations=[0, 20],
        fronts=limits,
        return_holder=SITES[0],
        forecast=float(abs(np.linalg.matrix_power(u, 4)[0, 0]) ** 2),
        measured=float((abs(both[loc[:, 0] == 0]) ** 2).sum()),
        balanced=float(abs(alone(0, 0)[0]) ** 2),
        biased=float(abs(left[0]) ** 2),
    )


def read(mounted=False):
    chart = wiring(mounted)
    train = saved(refraction)
    assert all(
        chart[k] == train[k] for k in ("release", "manifest_sha256", "archive_sha256")
    )
    control = train["registered"][0]
    curvature = refraction.decode(control["left"], control["right"])
    g = float(curvature["exchange"].mid)
    price = float(refraction.calibrate(control["visit"])["price"].mid) / 8
    trials = []
    chi = None
    for offset in (0, 17):
        law, pair = prepare(chart, offset)
        advance = expm(-1j * law._generator(law.layers[0]))
        for b, c in combinations(ACTIVE[1:-1], 2):
            length = c - b
            for crossed in (True, False):
                a, d = ACTIVE[0], ACTIVE[-1]
                arms = (a, c, b, d) if crossed else (a, b, c, d)
                record = detector(pair, advance, *arms)
                obs = decode(record)
                slope, turns = infer(obs["wrapped"], length)
                if chi is None:
                    assert length == 2 and offset == 0 and crossed
                    chi = slope
                expected = 32 * chi * length if crossed else 0
                lifted = obs["wrapped"] + 2 * np.pi * turns
                # Two simultaneous transfers. A right hop adds the indicated price.
                w = np.hypot(g, chi * (4 * offset + np.array([8, -8])))
                strength = float(np.prod((g * np.sin(w) / w) ** 2))
                predict = float(strength * abs(np.cos(expected / 2)))
                assert abs(lifted - expected) < 1e-11
                assert abs(abs(fringe(record["joint"])) - predict) < 1e-11
                trials.append(
                    dict(
                        offset=offset,
                        crossed=crossed,
                        length=length,
                        ports=record,
                        reading=obs,
                        turns=turns,
                        lifted_slope=slope,
                        predicted_modulus=predict,
                    )
                )
    # A supplied nonseparable phase on one launch term spoils the connected null.
    marked = detector(pair, advance, 0, 5, 7, 20, mark=0.25)
    return dict(
        **chart,
        active=ACTIVE,
        counts=1,
        independent_price=price,
        measured_mass=float(curvature["mass"].mid),
        chi=chi,
        first_zero=float(np.pi / (32 * chi)),
        trials=trials,
        flight=flight(chart, g, chi),
        marked=marked,
        marked_reading=decode(marked),
    )


if __name__ == "__main__":
    step.cli(read, __file__)
