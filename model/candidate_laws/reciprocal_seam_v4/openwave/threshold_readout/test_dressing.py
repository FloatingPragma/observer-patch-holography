"""Check independent source prices, loop calibration and connected readout."""

from itertools import pairwise, product
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import dressing as d
from ...runner import check

SAVED = json.loads(Path(d.__file__).with_suffix(".json").read_bytes())
CHART = SAVED["chart"]


def test_replay():
    check(d.read(), SAVED)


def test_every_stop_preserves_total_probability_before_port_readout():
    # A two-ulp radial error repeated over 256 steps can dominate the
    # small interference signal even though the exact sweep is unitary.
    phases = np.exp(1j*np.arange(15)/8)
    f = np.diag(phases)
    z = d.flights((1 + 2*np.finfo(float).eps)*f)
    expected = phases**np.arange(d.WINDOW+1)[:, None] / np.sqrt(15)
    np.testing.assert_allclose(z, expected, rtol=0, atol=3e-14)
    np.testing.assert_allclose(np.sum(abs(z)**2, axis=1), 1, rtol=0, atol=1e-15)
    with pytest.raises(AssertionError):
        d.flights(.999*f)


def test_exterior_and_all_charges():
    edges = set(d.m.collapse.vacuum.modes()[0].seams)
    for j in d.CUTS:
        for x, y, z in product((-1, 1), repeat=3):
            u = x * d.A + y * d.B
            u[j] += z
            law, _ = d.sector(CHART, u)
            outward = np.zeros(80, int)

            def add(i, k, f):
                assert tuple(sorted((i, k))) in edges
                outward[i] += f
                outward[k] -= f

            for p in CHART["exterior"]:
                add(*p)
            for k, route in CHART["paths"]:
                assert (route[-1], route[0]) == d.BONDS[k - 1]
                for a, b in pairwise(route):
                    add(a, b, u[k - 1])
            for word, flux in zip(law.words, law.fluxes, strict=True):
                keep = outward.copy()
                for (a, b), f in zip(law.edges, flux, strict=True):
                    add(a, b, f)
                charges = np.zeros(80, int)
                charges[[0, 1]] = 1
                charges[list(law.owners)] = np.where(np.array(word) == 5, -3, 1)
                np.testing.assert_array_equal(outward, charges)
                outward = keep


def test_receivers_and_mixed_control():
    for x, y in product((-1, 1), repeat=2):
        u = x * d.A + y * d.B
        law, fields = d.sector(CHART, u)
        # Unread position marks. The uniform incoherent mixture stays I/15.
        f = np.eye(15)
        for group in law.layers:
            f = expm(-1j * law._generator(group)) @ f
        marked = np.linalg.matrix_power(f, 4).T
        np.testing.assert_allclose(
            marked.conj().T @ marked, np.eye(15), rtol=0, atol=1e-13
        )
        for j in d.CUTS:
            sign = 1 if j < 2 else -1
            sharp = np.eye(15)[np.flatnonzero(fields[:, j] == 4 * sign)[0]]
            # The receiver itself can have a different price.
            for scale in (1, 1.05):
                p = d.ports(
                    CHART, u, j, np.vstack((law.launch(), sharp, marked)), scale
                )
                cost, means = d.read_field(p, sign)
                assert abs(cost - scale / 108) < 1e-13
                assert abs(means.mean() - fields[:, j].mean()) < 1e-13
                np.testing.assert_allclose(
                    means, abs(marked) ** 2 @ fields[:, j], rtol=0, atol=1e-13
                )


def test_cross_terms_and_time_window():
    a, b = [np.array(SAVED[n]) for n in ("inner_to_outer", "outer_to_inner")]
    broad, fine = SAVED["broad"], SAVED["fine"]
    gap = np.subtract(broad["gain"], fine["gain"])
    np.testing.assert_allclose(gap, (a + b) / 2, rtol=0, atol=1e-13)
    assert abs(b[1]) < 1e-13 and a[1] < -0.27
    assert gap[2] < -0.37 and gap[3] > 0.48
    assert broad["no_separation"][3] < 0.21 and broad["gain"][3] > 1.45
    budgets = SAVED["cross_limit_and_bound"]
    for release in (broad, fine):
        assert (
            abs(release["infinite_gain"] - release["gain"][-1])
            <= release["window_bound"] / d.WINDOW
        )
    m, w = budgets["inner_to_outer"]
    n, z = budgets["outer_to_inner"]
    assert m + w / d.WINDOW < -0.042 and n - z / d.WINDOW > 0.010
    assert (
        fine["infinite_gain"]
        - broad["infinite_gain"]
        - (broad["window_bound"] + fine["window_bound"]) / d.WINDOW
        > 0.0068
    )


def test_first_sweep_direction_for_arbitrary_inputs():
    # Pull back both inner cuts through the first sweep. The entire matrices
    # are independent of the two outer settings, up to roundoff.
    for y in (-1, 1):
        controls = []
        for x in (-1, 1):
            f, fields = d.prediction(x * d.A + y * d.B, np.pi / 4, 1 / 108)
            controls.append([f.conj().T @ np.diag(fields[:, k]) @ f for k in (1, 3)])
        np.testing.assert_allclose(*controls, rtol=0, atol=1e-13)


def test_precision():
    eps = 1e-6
    delta = 2 * np.sqrt(2) * eps
    phase = np.arcsin(delta) * 2
    assert phase / 16 < 3.54e-7
    assert 4 * (2 * delta + delta**2 + phase) / (np.sin(16 / 108) - phase) < 0.00031
    g, chi = SAVED["calibration"]["g_interval"], SAVED["calibration"]["chi_interval"]
    assert max(abs(np.subtract(g, np.pi / 4))) < 1.38e-8
    assert max(abs(np.subtract(chi, 1 / 108))) < 2.32e-9
    assert 8 * 3 * d.WINDOW * (112 * 2.32e-9 + 4 * 1.38e-8) < 0.00194
