"""Check the occupation subtraction on a filled band and with varied instruments."""

import numpy as np
import pytest
from scipy.linalg import expm

from ...reciprocal_seam_v6.geometry import load_sphere
from ..reader import Band
from ..wilson.source import Counts
from .experiment import compare, contrasts
from .law import Law, hopping
from .readout import low_mode, read


def test_reset_in_the_filled_band_including_a_counter_erasure():
    g = load_sphere(1)
    t = hopping(g)
    law = Law()
    n = g["n"]
    trial = law.matter(t, "weak", [2] * n).toarray()
    eigen, modes = np.linalg.eigh(trial)
    occupied = modes[:, eigen < 0]
    sea = occupied @ occupied.conj().T
    # Prepare the two reservoirs from the *same* sea in both comparisons.
    # After the erasure it is no longer an equilibrium sea.
    for q in (2, 0):
        k = law.matter(t, "weak", [q]*n).toarray()
        u = expm(-0.04j * k)
        data = contrasts(law, t, q, "weak", turns=6, step=0.04, tilt=(0, 0, 0))
        for axis, pulse in enumerate((np.array([[0, 1], [1, 0]]),
                                      np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]))):
            basis = np.linalg.eigh(pulse)[1]
            response = np.kron(np.outer(basis[:, 0], basis[:, 0].conj()), np.eye(2*n))
            outputs = []
            for spin in (0, 1):
                launch = np.kron(basis[:, 1], np.eye(2*n)[spin])
                p = np.outer(launch, launch.conj())
                low = (np.eye(4*n) - p) @ sea @ (np.eye(4*n) - p)
                for state in (low, low+p):
                    after = u @ state @ u.conj().T
                    outputs.append(np.trace(response @ after).real)
            assert min(outputs) > 10  # both detector banks see the sea
            excess = (outputs[1] - outputs[0] + outputs[3] - outputs[2]) / 2
            assert abs(excess - data[axis].parity[0]) < 1e-11


@pytest.mark.parametrize("level", [1, 2])
def test_pair_of_edges_against_independent_diagonalization(level):
    g = load_sphere(level)
    t = hopping(g)
    panel = compare(g, t, Law(), origin=17)
    assert panel["selection"].magnitude == 2
    smallest = min(abs(np.linalg.eigvalsh(t.toarray())))
    for block, expected in (("colour", 8), ("weak", 12)):
        result = panel["blocks"][block]["measurement"]
        exact = np.hypot(smallest, expected)
        assert result.addition.low <= exact <= result.addition.high
        assert result.addition.high - result.addition.low < 0.023
        assert result.shift.low <= expected <= result.shift.high
        # Reverse the order, switch clocks and measure at a new home.
        active = contrasts(Law(), t, -2, block, origin=3, clock="weak", step=0.05)
        empty = contrasts(Law(), t, 0, block, origin=3, clock="weak",
                          turns=35, step=0.08)
        out = read(active, empty, 1e-7)
        assert out.addition.low <= exact <= out.addition.high
        assert out.shift.low <= expected <= out.shift.high


def test_altered_law_noisy_measurements_and_indistinguishable_fixed_term():
    g = load_sphere(1)
    t = hopping(g)
    baseline = compare(g, t, Law(cost=60))
    for block in baseline["blocks"].values():
        assert block["measurement"].shift.low == 0
        assert block["measurement"].shift.high < 0.026
    altered = compare(g, t, Law(cost=8))
    assert altered["selection"].magnitude == 3
    for block, expected in (("colour", 12), ("weak", 18)):
        observed = altered["blocks"][block]["measurement"]
        assert observed.shift.low < expected < observed.shift.high

    record = compare(g, t, Law())
    active = record["blocks"]["weak"]["active"]
    # A term that survives the erase operation gives identical reads.
    matched = read(active, active, 1e-7)
    assert matched.shift.low == 0
    rng = np.random.default_rng(202)

    def jitter(seq):
        return tuple(np.clip(seq + rng.uniform(-1e-5, 1e-5, len(seq)), 0, 1))

    def perturb(panel):
        return [Counts(jitter(r.clock), jitter(r.parity)) for r in panel]

    for _ in range(10):
        inferred = read(perturb(active), perturb(record["erased"]), 1e-5)
        assert inferred.shift.low < 12 < inferred.shift.high
    with pytest.raises(ValueError, match="matched directions"):
        read(active[:2], active, 0)
    with pytest.raises(ValueError, match="window unresolved"):
        low_mode(np.ones(9) / 2, 0.1, Band(0.1, 0.1))
    with pytest.raises(ValueError, match="too long"):
        contrasts(Law(), t, 2, "colour", step=0.3)
