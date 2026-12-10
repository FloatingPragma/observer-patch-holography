"""Infer a finite ring mobility from one endpoint and predict a second phase comparison."""
import argparse
import json
from math import cos, isclose, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.stats import beta

from ...row_26.free_pair_binding import experiment as ring


HERE = Path(__file__).resolve().parent
SITES = 9
PULSE = pi / 2
CALIBRATION_COPIES = 2_000_000
HELD_COPIES = 200_000
# Probability of missing any of the three binomial probabilities is at most 0.01.
TAIL = .01 / 6
SHAPE_ERROR = 18 / 17**4


def interval(hits, total):
    return [float(beta.ppf(TAIL, hits, total - hits + 1)),
            float(beta.ppf(1 - TAIL, hits + 1, total - hits))]


def amplitude_error(action):
    return 1 / 225 + action * SHAPE_ERROR


def infer_and_predict(calibration):
    # A is the coefficient of 1-cos(q), in exchange units per ring translation.
    # The separated block begins at 32, so the narrow bound band admits A<0.2.
    error = amplitude_error(PULSE)
    rate_low = brentq(lambda x: x/2 + x**3/6 - max(0, sqrt(calibration[0]) - error),
                      0, .2 * PULSE) / PULSE
    rate_high = brentq(lambda x: x/2 - x**3/6 - sqrt(calibration[1]) - error,
                       0, .2 * PULSE) / PULSE
    x_low, x_high = pi * rate_low, pi * rate_high
    remainder = 7 * x_high**3 / 12 + x_high**5 / 12 + 4 * amplitude_error(pi)
    return [rate_low, rate_high], [x_low - remainder, x_high + remainder]


def report():
    book = json.loads((ring.HERE / "enrolment.json").read_text())
    assert book["manifest_sha256"] == "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
    # Variational error of the first lattice secant and its eight other phase values.
    energy_error = SHAPE_ERROR / 17**3 + SHAPE_ERROR**2 / 14
    first_phase = 1 - cos(2 * pi / SITES)
    secant_error = 2 * energy_error / first_phase
    assert 2 * energy_error + 2 * secant_error < SHAPE_ERROR
    assert 0 < 1/34 - secant_error < 1/34 + secant_error < .2
    index, twice = ring.native(SITES, 2, ring.prepare(book))
    h = twice / 2
    a, b = index[(0, 1)], index[(1, 2)]
    basis = np.eye(len(h))
    sharp = basis[:, a]
    release = expm(-1j * PULSE * h)
    p_cal = float(abs((release @ sharp)[b])**2)
    rng = np.random.Generator(np.random.PCG64(202612101))
    hits = int(rng.binomial(CALIBRATION_COPIES, p_cal))
    cal_interval = interval(hits, CALIBRATION_COPIES)
    rates, prediction = infer_and_predict(cal_interval)

    # Held receiver. Swap sites 1 and 2, apply the isolated half-exchange on 0,1,
    # then undo the first swap. The common vacancy at site 1 is restored.
    def permutation(i, j):
        perm = np.eye(SITES, dtype=int)
        perm[[i,j]] = perm[[j,i]]
        image = perm.argmax(axis=1)
        columns = [index[tuple(sorted((image[x], image[y])))] for x,y in index]
        return basis[:, columns]

    swap = permutation(1, 2)
    half = expm(-1j * PULSE * (basis - permutation(0, 1)) / 2)
    circuit = swap @ half @ swap
    full_release = expm(-1j * pi * h)
    probabilities, samples, bounds = [], [], []
    for start, sign in ((a, 1), (b, -1)):
        source = circuit[:, start]
        target = (basis[:, a] + sign * 1j * basis[:, b]) / sqrt(2)
        assert abs(abs(np.vdot(source, target)) - 1) < 1e-12
        p = float(abs((full_release @ source)[a])**2)
        n = int(rng.binomial(HELD_COPIES, p))
        probabilities.append(p)
        samples.append(n)
        bounds.append(interval(n, HELD_COPIES))
    contrast = [bounds[1][0] - bounds[0][1], bounds[1][1] - bounds[0][0]]
    assert 0 < prediction[0] < contrast[0] < contrast[1] < prediction[1]

    # Independent diagnostic, withheld from the inversion and its prediction.
    energies = []
    for m in range(5):
        q = 2 * pi * m / SITES
        columns = np.zeros((len(h),4), complex)
        for home in range(SITES):
            for r in range(1,5):
                pos = index[tuple(sorted((home, (home + r) % SITES)))]
                columns[pos,r-1] = np.exp(1j * q * (home + r/2)) / 3
        block = columns.conj().T @ h @ columns
        g = cos(q/2)
        reduced = np.diag([17,34,34,34-(-1)**m*g]) - g * (np.eye(4,k=1) + np.eye(4,k=-1))
        np.testing.assert_allclose(block, reduced, atol=5e-13)
        lowest = float(np.linalg.eigvalsh(reduced)[0])
        assert abs(lowest - (17-g*g/17)) <= SHAPE_ERROR
        energies.append(lowest)
    exact_rate = (energies[1] - energies[0]) / (1-cos(2*pi/SITES))
    assert rates[0] < exact_rate < rates[1]
    return dict(release=book["release"], manifest_sha256=book["manifest_sha256"],
                owners=book["ring"], local_reference=book["hand"], calibration_action=PULSE,
                held_action=pi, seed=202612101,
                calibration=dict(exact_probability=p_cal, hits=hits, copies=CALIBRATION_COPIES,
                                 probability_interval=cal_interval),
                inferred_cosine_coefficient=rates, inferred_inverse_coefficient=[1/rates[1],1/rates[0]],
                held_phase_contrast_forecast=prediction,
                held=dict(exact_plus_minus=probabilities, hits_plus_minus=samples,
                          copies_per_phase=HELD_COPIES, difference_minus_plus_interval=contrast,
                          parked_probability_both_phases=.5),
                band_diagnostic=dict(energies_at_nonnegative_phases=energies,
                                     inverse_first_lattice_secant=1/exact_rate,
                                     inverse_first_parabolic_secant=(2*pi/SITES)**2/(2*(energies[1]-energies[0]))))


def verify(actual, recorded, path="receipt"):
    if isinstance(actual, dict):
        assert actual.keys() == recorded.keys(), path
        for key, value in actual.items():
            verify(value, recorded[key], f"{path}.{key}")
    elif isinstance(actual, list):
        assert len(actual) == len(recorded), path
        for i, (value, expected) in enumerate(zip(actual, recorded)):
            verify(value, expected, f"{path}[{i}]")
    elif isinstance(actual, float):
        assert isinstance(recorded, float) and isclose(actual, recorded, rel_tol=2e-10, abs_tol=5e-13), path
    else:
        assert type(actual) is type(recorded) and actual == recorded, path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    arguments = parser.parse_args()
    result = report()
    if arguments.verify:
        verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified sharp-source calibration and held phase-dependent vacancy coincidence.")
    else:
        print(json.dumps(result, indent=2))
