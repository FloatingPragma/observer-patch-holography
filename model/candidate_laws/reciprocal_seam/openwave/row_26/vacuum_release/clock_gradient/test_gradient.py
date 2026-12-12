"""Finite checks independent of the mode summation and release code."""

from itertools import combinations
import json
import math
from types import SimpleNamespace

import networkx as nx
import numpy as np
from pytest import approx

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.clock_gradient import (
    gradient,
    measure,
    reader,
)


def close(a, b, rel, absolute):
    """Equal records; numbers agree to the tolerance, since BLAS builds differ in the last bits."""
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(close(a[k], b[k], rel, absolute) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(close(x, y, rel, absolute) for x, y in zip(a, b))
    numbers = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (a, b))
    if numbers and (isinstance(a, float) or isinstance(b, float)):
        return math.isclose(a, b, rel_tol=rel, abs_tol=absolute)
    return a == b


def test_material_moments():
    # A synthetic patch with arbitrary common-mode and anisotropic
    # displacements. Each outer seam closes the local three-way sum.
    ring = np.arange(6)
    g = nx.cycle_graph(6)
    g.add_edges_from(zip(ring, ring + 6, strict=True))
    rng = np.random.default_rng(13019)
    modes = rng.normal(size=(6, 3))
    shifts = {}
    for i in ring:
        shifts[(i - 1) % 6, i] = modes[i]
        shifts[i, 6 + i] = modes[i] - modes[(i + 1) % 6]
    shifts.update({(j, i): -z for (i, j), z in list(shifts.items())})
    vac = SimpleNamespace(graph=g, kick=lambda a, b: shifts[a, b])
    values = reader.velocity(vac, ring)
    for q in (1, -3, 0):
        hand = reader.rates(vac, ring)["samples"][str(q)]
        F, L, motion = gradient.hand(hand)
        x = modes + np.roll(modes, -1, axis=0)
        costs = np.exp(-q * q * (x * x).sum(axis=1) / 72)
        assert L == approx(costs, abs=2e-9)
        assert (
            abs(motion["inward"] + reader.VERTICES[:, 1] @ costs / 12)
            <= motion["rounding_bound"]
        )
        _, tensor = gradient.moment(F[0], L, q)
        assert tensor == approx(gradient.echoes(values[str(q)]), abs=2e-10)


def test_identical_work_reversal():
    A = np.array([[1] * 6, [1] * 6, [-1] * 6])
    B = np.array(
        [
            [1 - 2 * int(k in (i, j)) for k in range(6)]
            for i, j in combinations(range(6), 2)
            if (j - i) % 6 not in (1, 5)
        ]
    )
    for terms, expected in ((A, 1.0), (B, -1 / 3)):
        assert np.all(terms.prod(axis=1) == 1)
        assert np.allclose(terms.mean(axis=0), 1 / 3)
        assert np.allclose((terms * np.roll(terms, 1, axis=1)).mean(axis=0), expected)
    for q in ("1", "-3"):
        signs = gradient.waves()["tags"][q]["sign_control"]
        a, b = signs["all_alike"], signs["two_separated"]
        assert a["phase"] == b["phase"] and a["inverse_recoil"] == b["inverse_recoil"]
        assert a["motion"] == approx(-3 * b["motion"])
        for z in (a, b):
            assert z["spread"] * z["motion"] < 0
            assert z["echo_gradient"] == approx(z["motion"])


def test_smooth_tensor():
    # Arbitrary third jets of K(x,y)=K(y,x), H_abc = d_a d'_b d'_c K.
    T = np.random.default_rng(2602).normal(size=(2, 2, 2))
    T += T.swapaxes(1, 2)
    n = reader.VERTICES * np.sqrt(3)
    raw = np.einsum(
        "ia,ibc,abc->i", n, n[:, :, None] * n[:, None, :] + np.eye(2) / 2, T
    )
    origin = n.T @ raw / 12
    dD = np.array([T[:, i, :].T + T[:, i, :] for i in (0, 1)])
    dV = (np.trace(dD, axis1=1, axis2=2)[:, None, None] * np.eye(2) - dD) / 8
    computed = 5 / 4 * np.trace(dV, axis1=1, axis2=2) - 1.5 * np.einsum("iia->a", dV)
    assert computed == approx(origin, abs=1e-14)


def test_stations():
    records = json.loads((reader.HERE / "stations.json").read_bytes())
    result = measure.run(records)
    # Readings carry nine significant digits; exact zeros and cancelled differences move by about 1e-17.
    assert close(json.loads((reader.HERE / "readings.json").read_bytes()), result, 1e-8, 1e-15)
    for row in result["stations"].values():
        assert row["tags"]["0"]["echo_gradient"] == 0
        for q in ("1", "-3"):
            z = row["tags"][q]
            assert z["motion"]["no_tip"] > 1.35 * z["held_inward"]
            assert 1.0 < z["fraction"] < 1.20
            assert z["motion"]["rounding_bound"] < 1e-10
    for q in ("1", "-3"):
        assert result["stations"]["21"]["tags"][q]["fraction"] < 1.005
        r = result["continuum"]["tags"][q]["ratios"]
        assert r["phase"] > 1 > r["spread"] > 0 > r["phase_difference"]
        assert r["switch_frequency"] == 0
        assert r["inverse_recoil"] > r["transverse_inverse_recoil"]
        assert abs(r["inverse_recoil"] - 1) > 0.015
