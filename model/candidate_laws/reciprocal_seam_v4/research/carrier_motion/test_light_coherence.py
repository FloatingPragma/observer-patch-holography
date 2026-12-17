"""Independent checks of the terminal interference experiment."""

from itertools import combinations, product

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.electric import swap_term

from . import light_coherence as r
from .test_motion import same, saved


def test_replay_and_forward_check():
    result = r.make()
    same(result, saved("light_coherence"))
    assert len(result["independent"]) == 36
    assert max(q["error"] for q in result["independent"].values()) < 2.2e-9
    assert result["independent"]["KZ"]["dropping_endpoint_phase"] > 0.14
    assert (
        min(
            row["bounded_score_radius"] for row in result["original_diagonals"].values()
        )
        < 0.000116
    )
    assert (
        max(
            row["bounded_score_radius"] for row in result["original_diagonals"].values()
        )
        < 0.000264
    )
    assert result["witness"]["bounded_score_radius_open"] < 0.000027
    assert result["min_modulus_over_all_cells"] > 1.559e-5


def test_meters_and_dressing():
    # The same probabilities can result from incompatible backaction.
    e = np.linspace(-4, 4, 17)
    for eta in (1, -1j):
        p = eta * np.exp(1j * e / 8)
        s = np.stack([(1 + p) / 2, (1 - p) / 2])
        np.testing.assert_allclose(abs(s[0]) ** 2, (1 + p.real) / 2, atol=1e-14)
        np.testing.assert_allclose((abs(s) ** 2).sum(axis=0), 1)
        # Taking away the phase of a sign amplitude preserves its
        # probability and changes a coherent cross term.
        assert np.max(abs(s[0].conj() * s[0, ::-1] - abs(s[0] * s[0, ::-1]))) > 0.2
    # Transport between divergence sectors is a telescoping shift,
    # even with an intervening occupied station on the route.
    source = saved("light_coherence_signs")
    order = source["visits"]
    edges = [s for layer in order for s in layer]
    j = {"P": np.zeros(8, dtype=int)}
    for k, edge in enumerate(edges):
        a, b = edge
        j[b] = j[a] - np.eye(8, dtype=int)[k]
    for site, edge in product(source["sites"], edges):
        i = edges.index(edge)
        a, b = edge
        q = swap_term(int(a == site), int(b == site), int(j[site][i]))
        next_site = a if q.left else b if q.right else site
        field = j[site].copy()
        field[i] = q.flux
        assert np.array_equal(field, j[next_site])
    assert j["Z"][edges.index("WZ")] == -1 and j["T"][edges.index("XT")] == -1


def test_open_split_and_third_setting():
    raw, table, blind = r.inputs()
    c, _ = r.matrices(raw, table, blind, "P")
    rho = c.swapaxes(-1, -2)
    for a, b in combinations(range(9), 2):
        labels = raw["pairs"][r.SITES[a] + r.SITES[b]]
        for beta, key in [(0, "zero"), (-np.pi / 2, "quarter"), (np.pi / 3, "spare")]:
            q = np.eye(9, dtype=complex)
            q[[a, b]] = q[[b, a]]
            gate = expm(-1j * np.pi / 4 * (np.eye(9) - q))
            gate[:, b] *= np.exp(1j * beta)
            p = np.diagonal(gate @ rho @ gate.conj().T, axis1=-2, axis2=-1).real
            y = r.bins(labels[key])
            np.testing.assert_allclose(p[..., [a, b]], y[..., :2], atol=4e-8, rtol=0)
            np.testing.assert_allclose(
                p.sum(axis=-1), y.sum(axis=-1), atol=1e-7, rtol=0
            )
    # Replacing only one contrast with a scrambled sample contradicts
    # the reserved measurement on the same source and both sign cohorts.
    raw["pairs"]["KZ"]["zero"] = raw["pairs"]["KZ"]["scramble"]
    with pytest.raises(AssertionError):
        r.matrices(raw, table, blind, "P")


def test_echo_from_reversed_local_swaps():
    raw, table, blind = r.inputs()
    u = np.eye(9, dtype=complex)
    for group in reversed(raw["visits"]):
        h = np.zeros_like(u)
        for edge in group:
            i, j = map(r.SITES.index, edge)
            t = np.eye(9)[i] - np.eye(9)[j]
            h += np.outer(t, t)
        u = expm(-3j * np.pi * h / 4) @ u
    np.testing.assert_allclose(u, r.echo_order(raw["visits"]), atol=1e-13)
    for home in "PW":
        c, _ = r.matrices(raw, table, blind, home)
        # Query the whole nine-bin echo, once with coherence removed.
        for name, z in [("echo", c), ("dephased_echo", c * np.eye(9))]:
            pred = np.diagonal(u @ z.swapaxes(-1, -2) @ u.conj().T, axis1=-2, axis2=-1)
            seen = r.bins(raw[name], 9)
            assert abs(pred - seen).max() < 1e-8
    bright, quiet = [
        r.bins(raw[k], 9).sum(axis=(1, 2))[:, 0] for k in ("echo", "dephased_echo")
    ]
    assert min(bright - quiet) > 0.6799


def test_nine_alternatives_on_every_record():
    raw, table, blind = r.inputs()
    c, _ = r.matrices(raw, table, blind, "P")
    results = r.witness(raw, c)
    assert np.min(results["lower_bounds"]) > 8.296
    assert min(results["after_discarding_both_signs_and_source"]) > 8.618
    # Independent conservative normalization uses the largest observed
    # open probability over every available delivery for each endpoint.
    d = np.zeros((2, 2, 4, 9))
    for pair, q in raw["pairs"].items():
        i, j = map(r.SITES.index, pair)
        d[..., [i, j]] = np.maximum(d[..., [i, j]], r.bins(q["open"])[..., :2])
    d += r.ENTRY
    scalar = abs(c) - r.OFF
    for i in range(9):
        scalar[..., i, i] = d[..., i]
    ratio = (scalar / np.sqrt(d[..., None, :] * d[..., None])).sum(axis=(-1, -2)) / 9
    assert ratio.min() > 8.295
    # A mixture of all nine possible eight-site supports saturates the
    # bound and has all 36 cross entries nonzero.
    components = np.ones((9, 9)) - np.eye(9)
    control = components.T @ components / 8
    assert (control > 0).all() and control.sum() / 9 == 8
