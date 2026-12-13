"""Impulse comparison of two copies of a stationary charged end mode."""

from itertools import pairwise

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from ..row_30 import end_action as end
from ..row_30 import waves

EDGES = tuple(pairwise(waves.PATH))
INTER = EDGES[1::2]
CELLS = np.repeat(np.arange(5), 2)
HELD = (7, -8, 12, 4)


def loops(links):
    graph = nx.Graph()
    graph.add_edges_from(sorted(links))
    graph.remove_edges_from(EDGES)
    return [nx.shortest_path(graph, b, a) for a, b in INTER]


def guide(links, f):
    s, ix, outside = waves.short.alternating(links, f, waves.PATH)
    parts = end.boundary((6 * f + 9) / 216)
    stiffness = end.stiffness(parts, 5)
    values, v = np.linalg.eigh(stiffness)
    assert values[0] < parts[1] < values[1]
    ray = v[:, 0] * (-1) ** CELLS
    return s, ix, outside, ray


def pulse(s, ix, shift):
    """First visit including every electric write. The exterior costs a scalar."""
    field = dict(zip(INTER, shift, strict=True))
    extra = np.array([field.get(edge, 0) for edge in s.edges])
    moved = Sector(
        s.edges,
        dict(zip(s.owners, s.initial, strict=True)),
        s.fluxes[0] + extra,
    )
    assert moved.words == s.words and moved.layers == s.layers
    np.testing.assert_array_equal(moved.fluxes, s.fluxes + extra)
    return expm(-1j * moved._generator(moved.layers[0]))[np.ix_(ix, ix)]


def odd(a, b):
    """Antisymmetric probability for each pair of columns, including all misses."""
    return (
        np.sum(abs(a[:, None] * b[None] - b[:, None] * a[None]) ** 2, axis=(0, 1)) / 4
    )


def forecast(profile, kick):
    return float(abs(profile @ np.exp(-1j * np.r_[0, np.cumsum(kick)])) ** 2)


def panel(links, f):
    s, ix, outside, ray = guide(links, f)
    a, b = end.neutral.layers(s, ix)
    assert abs(abs(np.vdot(ray, b @ a @ ray)) - 1) < 1e-13
    other = (-1) ** CELLS * ray
    adjacent = np.eye(10)[:, ::2]
    pairs = (adjacent[:, 1:] + adjacent[:, :-1]) / np.sqrt(2)
    bank = np.column_stack((ray, other, adjacent[:, -1], pairs))
    sharp = abs(ray) ** 2
    profile = sharp.reshape(5, 2).sum(axis=1)

    def compare(x):
        left, right = [pulse(s, ix, sign * np.array(x)) for sign in (1, -1)]
        # Unwrite both circulations. The two terminal bases now coincide.
        for v in (left, right):
            np.testing.assert_allclose(abs(v @ ray) ** 2, sharp, rtol=0, atol=1e-13)
        return odd(left @ bank, right @ bank)

    obs = np.array([compare([x] * 4) for x in range(13)])
    # Read each adjacent-cell phase magnitude from the independent equal pair.
    # The oriented signs in the held pulse are supplied by the common wiring.
    k = np.arccos(np.clip(1 - 4 * obs[:, 3:], -1, 1))
    k[0] = 0
    held = [np.sign(x) * k[abs(x), j] for j, x in enumerate(HELD)]
    target = forecast(profile, held)
    return dict(
        f=f,
        exterior=outside,
        cell_probabilities=profile.tolist(),
        sweep_odd_vs_launch=odd(bank[:, :2], b @ a @ bank[:, :2]).tolist(),
        mode_odd=obs[:, 0].tolist(),
        sign_flip_odd=obs[:, 1].tolist(),
        point_odd=obs[:, 2].tolist(),
        adjacent_odd=obs[:, 3:].tolist(),
        held_predicted_odd=(1 - target) / 2,
        held_measured_odd=float(compare(HELD)[0]),
    )


def read(mounted=False):
    links = waves.wiring(mounted)
    return dict(
        release=waves.step.s.RELEASE,
        level=4,
        seed=waves.step.s.SEED,
        manifest_sha256=waves.step.PIN,
        archive_sha256=waves.step.DIGEST,
        path=list(waves.PATH),
        return_paths=loops(links),
        stop=1,
        x=list(range(13)),
        held=list(HELD),
        panels=[panel(links, f) for f in (7, 0, -10)],
    )


if __name__ == "__main__":
    cli(read, __file__)
