"""Calibrate a sign from local answers. Test an entropy ceiling through release."""

import json
from fractions import Fraction as F

import numpy as np

from . import rim_information as r, strain_bank

DATA = json.loads(r.OUT.read_bytes())


def close(a, b, tol=2e-12):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def test_complete_lists_and_held_endpoint_probabilities():
    assert DATA == r.report()
    ref = np.array(DATA["reference"]["H_J_I"]) / r.UNIT
    assert 0 < r.BET / r.GAP < 1
    for name, t, angle in (
        ("plus", 1 / 12, np.pi / 4),
        ("minus", -1 / 12, np.pi / 4),
        ("idle", 1 / 12, 0),
        ("double", 1 / 12, np.pi / 2),
    ):
        for n, q in enumerate(r.release(t, angle)):
            row = DATA[name][n]
            triple = r.jr.marginal(q, r.TRIPLE)
            labels = np.array(row["class_probability"]) / r.UNIT
            for proj, prob, rank in zip(r.projectors(), labels, r.RANKS, strict=True):
                close(proj @ triple @ proj, proj * (prob / rank), 6e-11)
            # Local readings agree with the sum of odd outcomes on the triple.
            idx = r.EDGES.index((1, 3))
            close(1 - 2 * row["match"][idx] / r.UNIT, labels[2:].sum(), 2e-10)
            if name in ("idle", "double"):
                continue
            d = t * n
            expected = (
                r.jr.prepare(3)
                + d * (np.eye(27) - 3 * np.eye(27)[r.jr.swaps(3)[0, 2]]) / 54
            )
            close(triple, expected)
            for i in range(5):
                close(r.jr.marginal(q, (i, i + 1)), r.jr.prepare(2))
            close(
                np.array(row["at_B"]) / r.UNIT
                - np.array(DATA["reference"]["at_B"]) / r.UNIT,
                [0, 0, d / 3, 2 * d / 3, d / 3],
                2e-10,
            )
            dh, dj, di = np.array(row["H_J_I"]) / r.UNIT - ref
            close(r.entropy(np.linalg.eigvalsh(triple)), dh + ref[0], 7e-11)
            if n:
                assert dh * d > 0 and dj * d < 0 and di * d < 0
                assert dh + (r.BET / r.GAP) * dj < -0.001
                assert dh + r.RAW * di < 0
    close(DATA["idle"][1]["H_J_I"], DATA["reference"]["H_J_I"])
    # Full exchange moves the hidden comparison onto an adjacent link.
    double = DATA["double"][1]
    close(double["match"][r.EDGES.index((2, 3))] / r.UNIT, 28 / 73 - 1 / 18, 6e-11)
    assert double["H_J_I"][0] > DATA["reference"]["H_J_I"][0]
    assert double["H_J_I"][1:] == DATA["reference"]["H_J_I"][1:]


def test_next_pressure_from_the_controller_not_the_launch_decoder():
    # At B the sequence 481,290,291,288 has the order of the bank at A.
    # The disjoint 483,480 turn commutes with the restored price and the probe.
    for t in (1 / 12, -1 / 12):
        _, after = r.release(t)
        probe = r.jr.marginal(after, (3, 2, 1, 0))
        hist = strain_bank.pointer_probe(probe)
        close(hist.sum(-1), 1)
        slopes = strain_bank.slope(hist)
        close(slopes[0, 0] - slopes[1, 0], (17 / 73 + t / 3) / 6)


def test_ceiling_beyond_prepared_family_and_direct_reader_limit():
    # Every common distribution of C and endpoint sign on 27 labels is
    # representable. Here include zeros, coherent changes and endpoint bias.
    ref = np.repeat(np.array([4, 2, 2, 1]) / 73, r.RANKS)
    p0 = 17 / 73
    cost = np.repeat([0, 1.5, 0.5, 2], r.RANKS)
    gen = np.random.default_rng(1290)
    for p in (ref, *np.eye(27), *gen.dirichlet(np.full(27, 0.7), size=64)):
        u = p[-9:].sum()
        h = r.entropy(p) - r.entropy(ref)
        q = r.gap(u, 1 / 3) - r.gap(p0, 1 / 3)
        a = r.gap((1 - u) / 2, 1 / 3) - r.gap((1 - p0) / 2, 1 / 3)
        d = r.BET * ((p - ref) @ cost)
        assert h + r.BET / r.GAP * q <= d - (1 - r.BET / r.GAP) * r.gap(u, p0) + 1e-13
        if u <= 1 / 3:
            assert h + r.RAW * a <= d - 0.11 * r.gap(u, p0) + 1e-13
    # A valid high odd-rate preparation with unchanged nearest sum.
    alt = np.repeat(np.array([0.5, 0, 8.5, 0]) / 73, r.RANKS)
    close(alt @ cost, ref @ cost)
    response = r.gap((1 - 68 / 73) / 2, 1 / 3) - r.gap((1 - p0) / 2, 1 / 3)
    assert r.entropy(alt) - r.entropy(ref) + r.RAW * response > 0.277
    # Exact sign multiplicities, reference support, log-weight comparisons.
    assert F(27, 73) > F(4, 12)
    assert sum([40, 16, 16, 1]) == 73
    assert F(28, 17) ** 3 > 4
    assert 1 - r.RAW * 175 / 832 > 0.11
