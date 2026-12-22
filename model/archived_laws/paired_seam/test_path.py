"""Check the travelling pair, the clock ambiguities and the number response."""

import numpy as np
import pytest
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply

from .cell import weights
from .conversion import read, trial
from .path import locate, observe, path_check, times_from_totals
from .sector import Law, Pair
from .test_fermions import two_sites


@pytest.fixture(scope="module")
def result():
    return path_check()


def test_remote_coincidences_from_counts(result):
    assert len(result["owners"]) == 24
    assert result["owners"][-1] == 208
    for name, row in result["readings"].items():
        assert row["lower_at_0.001"] > 0.3
        assert row["together_from_eighth_contact"] > 0.5
        assert row["max_prediction_error"] < 1e-10
        assert row["elapsed"][0].low <= 20 <= row["elapsed"][0].high
        # The same preparation in a trap has no remote pair, even while
        # the creation and destruction of neutral pairs continues everywhere.
        trapped = observe(name, 24, 20, Law(hop=0.0))
        _, together = locate(trapped, weights()[name][2])
        assert np.max(abs(together[1:])) < 1e-10


@pytest.mark.parametrize("error,count", [(1e-6, 1), (1e-5, 4)])
def test_timing_aliases_survive_coarser_calibration(result, error, count):
    fit = read({r: trial(Law(), r, 0.2) for r in weights()}, error)
    for name, row in result["readings"].items():
        data = row["survey"]
        modes = weights()[name][2]
        baseline, local = locate(data, modes)
        rates = fit.weak.spectator, fit.colour.spectator
        if name == "weak":
            rates = rates[::-1]
        windows = times_from_totals(baseline, data.spectator, modes, len(local), rates, 25, error)
        assert len(windows) == count
        assert any(lo <= 20 <= hi for lo, hi in windows)


@pytest.mark.parametrize("block,bound", [("colour", 1.0), ("weak", 3.5)])
def test_isolated_band_and_line(result, block, bound):
    n = len(result["owners"])
    pair = Pair(Law(), block, n, closed=False)
    energies = np.linalg.eigvalsh(pair.h.toarray())
    assert energies[n - 2] < -1e-5
    assert abs(energies[n - 1]) < 1e-10
    assert energies[n] >= bound
    edge = np.hypot(weights()[block][0], 1)
    target = result["readings"][block]["lowest_pair_line"]
    assert abs(2 * edge + energies[0] - target) < 1e-10


def test_response_from_five_number_pulses_in_the_occupation_basis():
    # One colour mode per home, two weak modes. Prepare the lower even
    # product. A local phase on the colour number has harmonics -2 to 2.
    h, creates, _ = two_sites()
    eta = sum(sum(home) for home in creates)
    h += eta + eta.T
    ground = np.zeros(h.shape[0])
    ground[0] = 1
    numbers = []
    for home in creates:
        for i, create in enumerate(home):
            cost = 4 if i == 0 else 6
            angle = np.arctan2(1, cost) / 2
            ground = np.cos(angle) * ground - np.sin(angle) * (create @ ground)
        c = home[0]
        numbers.append((eye(h.shape[0]) + c @ c.T - c.T @ c).diagonal())
    assert np.linalg.norm(h @ ground - (ground @ (h @ ground)) * ground) < 1e-11
    angles = 2 * np.pi * np.arange(5) / 5
    inputs = ground[:, None] * np.exp(-1j * np.outer(numbers[0], angles))
    pair = Pair(Law(), "colour", 2, closed=False)
    edge = np.hypot(4, 1)
    for stop in (0.17, 0.55):
        final = expm_multiply(-1j * stop * h, inputs)
        readings = numbers[1] @ (abs(final) ** 2)
        harmonics = np.fft.fft(readings) / 5
        derivative = (1j * np.array([0, 1, 2, -2, -1]) @ harmonics).real
        vector = pair.release(pair.ket(0, 0), stop)
        kernel = np.vdot(pair.ket(1, 1), vector) * np.exp(-2j * edge * stop)
        assert abs(derivative - 2 * kernel.imag / edge**2) < 1e-12
        assert abs(derivative) > 1e-5
