"""Fresh removal and a competing port axis on the same Hamiltonian."""

import numpy as np
import pytest

from ...reciprocal_seam_v6.geometry import load_sphere
from .experiment import compare
from .hole import axes, detect, release
from .law import Law, hopping
from .prepare import prepare, removal


@pytest.mark.parametrize("level", [1, 2])
def test_prediction_without_release_data(level):
    g = load_sphere(level)
    t = hopping(g)
    law = Law()
    calibration = compare(g, t, law)
    result = release(g, t, law, calibration)
    assert result["elapsed"].low < 8 < result["elapsed"].high
    assert result["largest_error"] <= result["allowance"] < 0.009
    assert result["comparisons"][-1].home == {1: 12, 2: 48}[level]
    assert result["comparisons"][-1].predicted.low > 0.03
    settings = prepare(g, t, law, calibration)
    assert settings["missed_ground_weight"] < 1e-5
    assert settings["stress_input"]["load_work"] < 0
    assert settings["ramp_work"].high < 0
    assert settings["sudden_log_success_upper"] < -10
    prepared, leakage = removal(t, settings["stress_input"]["label"] * law.blocks()["weak"][0],
                                0.10, settings["gates"], 8)
    assert max(leakage) <= settings["blocks"]["weak"].projector**2
    for report in result["comparisons"]:
        assert abs(prepared[report.home] - report.observed) <= settings["removal_error"]
        assert report.predicted.low < prepared[report.home] < report.predicted.high
        assert report.predicted.low < report.observed < report.predicted.high
        assert not report.predicted.low <= report.start <= report.predicted.high
    p, before, success, failure = detect(law, t, -2, 8)
    np.testing.assert_allclose([p, sum(before), sum(success), sum(failure)], [0.5, 1, 1, 0],
                               rtol=0, atol=1e-10)
    for report in result["comparisons"]:
        assert abs(success[report.home] - report.observed) < 1e-11
        assert abs(failure[report.home] - result["failure_deficits"][report.home]) < 1e-11


def test_removal_and_no_removal_using_projected_occupied_orbitals():
    g = load_sphere(1)
    t = hopping(g)
    law = Law()
    p, _, yes, no = detect(law, t, 2, 1)
    n = g["n"]
    b = law.matter(t, "weak", [2] * n)
    energies, vectors = np.linalg.eigh(b.toarray())
    occupied = vectors[:, energies < 0]
    u = (vectors * np.exp(-1j*energies)) @ vectors.conj().T
    # Compare against projecting the occupied subspace onto the empty outcome.
    empty = np.zeros(n)
    lost = np.zeros(n)
    for spin in (0, 1):
        for sign in (-1j, 1j):
            f = np.zeros(4*n, complex)
            f[[spin, spin+2*n]] = np.array([1, sign]) / np.sqrt(2)
            v = occupied @ (occupied.conj().T @ f)
            assert abs(np.linalg.norm(v)**2 - p) < 1e-12
            lost += (abs(u @ v)**2).reshape(2, n, 2).sum(axis=(0, 2)) / (4*p)
            projected = occupied - np.outer(f, f.conj() @ occupied)
            basis = np.linalg.qr(projected, mode="reduced")[0]
            difference = (abs(occupied)**2 - abs(u @ basis)**2).sum(axis=1)
            empty += difference.reshape(2, n, 2).sum(axis=(0, 2)) / 4
    np.testing.assert_allclose(yes, lost, atol=1e-11)
    np.testing.assert_allclose(no, empty, atol=1e-11)


def test_all_port_axes_leave_the_weak_excitation_ambiguous():
    table = np.array([axes(i) for i in range(12)])
    assert abs(table[0, 0] - 1) < 1e-12 and abs(table[0, 3]) < 1e-12
    np.testing.assert_allclose(table.sum(axis=1), 6, atol=1e-12)
    np.testing.assert_allclose(table.min(axis=1), 0, atol=1e-12)
    np.testing.assert_allclose(table.max(axis=1), 1, atol=1e-12)
