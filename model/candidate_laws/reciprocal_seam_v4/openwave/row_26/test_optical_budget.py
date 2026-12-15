"""Checks on the one-sweep screen and an independent reduced-spin replay."""

from fractions import Fraction as Q
from math import isclose, log
import json

import numpy as np

from . import optical_budget as o


def test_active_fraction():
    reg = json.loads(o.n.OUT.read_text())
    for region, sigma in zip(o.n.REGIONS, (Q(1, 8), Q(17, 84)), strict=True):
        # Also verifies the 42-column contact identities.
        r, co, si = o.probability(region)
        assert r == Q(2, 27)
        assert co == Q(2, 3) * Q(reg["regions"][region]["equal_three_slope"]) < 0
        assert si == sigma / 30 > 0
        w, words, _, _ = o.n.basis()
        hits = w[(words[:, list(map(o.n.LABELS.index, region))] == 0).all(axis=1)]
        assert np.array_equal(o.verify_channel(region), 72 * (hits.T @ hits))


def test_two_doublets():
    # Conditioned on the successful branch, each triple of doublets
    # has total spin 3/2 paired to singlet. The two contact qubits have
    # spin product -15/(4*9), i.e. odd probability 2/3.
    swap = np.eye(4)[[0, 2, 1, 3]]
    even = (np.eye(4) + swap) / 2
    odd = np.eye(4) - even
    rho = 2 * odd / 3 + even / 9
    turn = (np.eye(4) + 1j * swap) / (1 + 1j)
    rates = []
    for ell in range(4):
        phase = np.diag([1j**ell] * 2 + [1] * 2)
        tagged = phase @ rho @ phase.conj().T
        erased = np.diag(np.diag(tagged))
        for observed in (tagged, turn @ erased @ turn.conj().T):
            assert isclose(observed.trace().real, 1)
            assert isclose(np.trace(observed[::2, ::2]).real, 0.5)
        sent = turn @ tagged @ turn.conj().T
        rates.append(np.trace(sent[::2, ::2]).real)
    np.testing.assert_allclose(rates, [0.5, 7 / 9, 0.5, 2 / 9], atol=1e-14, rtol=0)
    info = sum(r * log(2 * r) + (1 - r) * log(2 * (1 - r)) for r in rates) / 4
    assert isclose(info, o.CODE_GAIN, abs_tol=1e-15)


def test_blank_upper_bound_and_receipt():
    stored = json.loads(o.OUT.read_text())
    actual = o.receipt()
    assert (
        actual["eligible_zero_rates"]
        == stored["eligible_zero_rates"]
        == ["1/2", "7/9", "1/2", "2/9"]
    )
    for region in o.n.REGIONS:
        p = o.c.probabilities(region)
        win = sum(min(Q(2, j + 1), 1) * v[0] for (_, j, _), v in p.items())
        assert win == Q(actual["blank_phase_success_at_most"]) == Q(22, 27)
        loss = sum(max(0, log((j + 1) / 2)) * v[0] for (_, j, _), v in p.items())
        assert isclose(
            loss, actual["blank_information_deficit_at_least"], abs_tol=1e-12
        )
        key = "nats_per_copy_blank_cos_sin"
        np.testing.assert_allclose(
            actual["regions"][region].pop(key),
            stored["regions"][region].pop(key),
            atol=2e-12,
            rtol=0,
        )
    for region in o.n.REGIONS:
        a, b = (data["fixed_channel_directions"][region] for data in (actual, stored))
        key = "shared_slope_nats"
        assert isclose(a.pop(key), b.pop(key), abs_tol=2e-12)
    key = "blank_information_deficit_at_least"
    assert isclose(actual.pop(key), stored.pop(key), abs_tol=1e-12)
    assert stored == actual


def test_independent_code_nulls():
    # Rebuild the true complex Hermitian variations using the reversed sweep,
    # then check the local spin slopes without the equal-pair conversion.
    n = o.n
    real, imag = n.powers()
    w = n.basis()[0]
    g = w.T @ w
    inv = np.rint(360 * np.linalg.inv(g)).astype(int)
    for target, arm in o.invisible().items():
        coefs = list(map(Q, arm["coefficients"]))
        assert sum(map(abs, coefs)) == 1
        dirs = []
        for table in (real, imag):
            change = sum(
                coeff * table[j] for coeff, j in zip(coefs, (1, 5, 2, 4), strict=True)
            )
            dirs.append((42 * change - change.trace() * n.EYE) / (42**2 * n.DEN))
        for name in n.REGIONS:

            def read(effect):
                op = inv @ effect
                return tuple(np.sum(x * op.T) / (360 * 6) for x in dirs)

            sector = o.c.effects(name)
            z = 0.0
            for (k, j, _), effect in sector.items():
                dp, im = read(effect)
                assert im == 0
                if (k, j) == (3, 3):
                    assert dp == 0
                z += float(dp) * log(j + 1)
            assert isclose(
                z, arm["shared_slope_nats"] if name == target else 0, abs_tol=1e-12
            )
