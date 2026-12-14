"""Three distinct two-link releases at the Level 4 relay, and a geometry check."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import networkx as nx
import numpy as np

from . import both_replies as reply, patch_charge as c
from ...dynamics import Sector
from ..rest_reference import step

OUT = Path(__file__).with_suffix(".json")
HUB = 483
LEAVES = (481, 480, 482)
HOLD = 290


def star():
    step.wire(False)
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as file:
        rows = file["primary_rows"]
        ports, _ = step.s.native_inputs(file["neighbors"], file["reverse"], rows)
        depths = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
        ids = [HUB, *LEAVES, HOLD]
        original = file["electric"][ids, 6].tolist()
        loads = rows[ids, 1].tolist()
    edges = {
        (i, int(j)): int(depths[i, k]) for i, row in enumerate(ports) for k, j in row
    }
    graph = nx.Graph(list(edges))
    cuts = {tuple(sorted(e)) for e in nx.bridges(graph)}
    assert set(graph[HUB]) == set(LEAVES)
    for i, j in [(HUB, i) for i in LEAVES] + [(481, HOLD)]:
        assert tuple(sorted((i, j))) in cuts and edges[i, j] == edges[j, i] > 0
    priorities = [edges[HUB, j] for j in LEAVES]
    assert priorities == [1, 2, 3] and edges[481, HOLD] == 24
    return dict(
        sites=ids,
        archive_settled_loads=loads,
        archive_settled_thirds=original,
        hub_priorities=priorities,
        held_link_priority=edges[481, HOLD],
    )


def build(first, second):
    # In the ordered triple (second,relay,first), A visits the last two holders.
    order = (second, HUB, first)
    edges = [(HUB, i) for i in (first, second)]
    flux = [2 if i == 481 else -1 for i in (first, second)]
    layers = np.zeros((2, 27, 27), complex)
    for word in combinations_with_replacement((1, 2, 3), 3):
        model = Sector(edges, dict(zip(order, word, strict=True)), flux)
        assert model.layers == ((0,), (1,)) and set(model.fluxes) == {tuple(flux)}
        rows = [
            c.a.WORDS.index(tuple(w[model.owners.index(j)] for j in order))
            for w in model.words
        ]
        eye = np.eye(len(rows))
        u, w = [np.column_stack([model.evolve(n, k) for k in eye]) for n in (1, 2)]
        for full, gate in zip(layers, (u, w @ u.conj().T), strict=True):
            full[np.ix_(rows, rows)] = gate
    return layers, flux


def mount(first, second, reference):
    gates, flux = build(first, second)
    # Scalar phase may differ between remountings, even with the same spectator.
    for u, r in zip(gates, reference, strict=True):
        np.testing.assert_allclose(u / u[0, 0], r / r[0, 0], rtol=0, atol=1e-13)
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    observations = {}
    for name, weights in [("reference", c.prepare()[1]), ("uniform", c.RANKS / 26)]:
        rho = sum(d * w for d, w in zip(branches, weights, strict=True))
        repeats = c.d.repeat(rho, gates[0])
        contrast = reply.links.p.measure(rho, gates)
        np.testing.assert_allclose(contrast, contrast[0, 0], atol=1e-13, rtol=0)
        direct = reply.links.neighbours(rho, gates)
        assert all(abs(value - 0.5) < 1e-12 for value in direct.values())
        forward = reply.echo.experiment(c.a.pair(rho, 1), gates, 0)
        reverse = reply.opposite(rho, gates, 0)
        dd = forward["double_difference"]
        assert max(map(abs, dd[:-1])) < 1e-12 and dd[-1] > 0.02
        np.testing.assert_allclose(dd, reverse["double_difference"], atol=1e-12, rtol=0)
        observations[name] = dict(
            repeat=round(repeats, 12),
            contrast=round(float(contrast[0, 0]), 12),
            first_leaf=[0, 2, forward["counts"][-1]],
            second_leaf=[1, 3, reverse["terminal"][-1]],
            reply_contrast=round(dd[-1], 12),
        )
    return dict(
        active_leaves=[first, second], outward_from_483=flux, observations=observations
    )


def verify_bounds():
    # At B=(1+sqrt(3))/2, B²=B+1/2. Check all box corners for
    # 11 sum v² - 3(sum v)² - 2 sum v - 3, v_i=1 or B.
    corners = []
    for k in range(4):
        a = 11 * k - 3 * k * k
        b = -6 * k * (3 - k) - 2 * k
        d = 9 * (3 - k) - 3 * (3 - k) ** 2 - 3
        p = 2 * d + 2 * a + b
        q = a + b
        assert (p, q) == [(-6, 0), (8, -6), (10, -6), (0, 0)][k]
        assert (p == q == 0) or p < 0 or (q < 0 and p * p < 3 * q * q)
        corners.append([p, q])
    # Common distances to within .035 on both leg and endpoint readings.
    tol = F(".035")
    lower = 1 - tol
    upper = F("1.044") + 2 * tol
    assert 3 * lower > 2 * upper and 3 * upper**2 < 4 * lower**2
    assert (4 * F("1.183") - 3) ** 2 < 3
    return dict(
        twice_corner_residuals_in_basis_one_sqrt3=corners,
        necessary_maximum_radius_above=1.183,
        zero_radius_below=1.022,
        absolute_distance_error_per_pair=0.035,
    )


def read():
    raw = reply.rim.OUT.read_bytes()
    assert (
        json.loads(raw)["if_zero_offset_and_dominant_energy"][
            "flat_radius_upper_in_ticks"
        ]
        == 1.022
    )
    geometry = star()
    base = c.a.layer_matrices()
    return dict(
        release=step.s.RELEASE,
        level=4,
        seed=step.s.SEED,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        dominant_rim_sha256=sha256(raw).hexdigest(),
        star=geometry,
        mounts=[mount(i, j, base) for i, j in combinations(LEAVES, 2)],
        conditional=verify_bounds(),
        measured_distances=None,
        measured_lag=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
