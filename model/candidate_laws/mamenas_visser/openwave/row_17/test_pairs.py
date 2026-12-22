"""Check the observed probabilities on two separately labelled site registers."""
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from .verify import exact_spectra

HERE = Path(__file__).parent


def test_exact_spectra_and_native_edges():
    exact_spectra()
    data = json.loads((HERE / "results.json").read_text())
    for label, board in (("cell", carrier.cell()), ("federation", carrier.federation(0))):
        path = data[label]["port_cycle"]
        assert len(set(path)) == len(path)
        assert all(b in board.neighbours[a] for a, b in zip(path, path[1:] + path[:1], strict=True))
    # At a positive cross sign the clipped contrast vanishes for all like signs.
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    code = np.kron(np.eye(6)[:, :3], np.eye(6)[:, :3])
    positive = (code + swap @ code) / 2
    for edge in law.LABELLING:
        ops = law.pair_kraus(law.seam_kraus(edge, 0))
        np.testing.assert_array_equal(ops[0] @ positive, positive)
        assert all(not np.any(k @ positive) for k in ops[1:])


def test_two_distinct_colours_and_all_reported_detector_bins():
    data = json.loads((HERE / "results.json").read_text())
    n = len(data["cell"]["port_cycle"])
    positions = np.arange(n)
    gaps = abs(positions[:, None]//2 - positions[None, :]//2)
    gaps = np.minimum(gaps, n//2 - gaps)
    for name, bank in data["cell"]["banks"].items():
        arm, separation, stop = name.split("/")
        distance = int(separation.removeprefix("gap"))
        cycles = int(stop.removeprefix("cycles"))
        launch = np.zeros((n, n), complex)
        for j in range(n//2):
            k = (j + distance) % (n//2)
            # First coordinate is red, second is blue. Include both colour orders.
            for a in (2*j, 2*j+1):
                for b in (2*k, 2*k+1):
                    if a != b:
                        launch[a, b] += (-1)**j
                        launch[b, a] += (-1)**j
        launch /= np.linalg.norm(launch)
        wave, refused = launch.copy(), []
        for _ in range(cycles):
            for start in (1, 0):
                for a in range(start, n, 2):
                    b = (a + 1) % n
                    swap = positions.copy()
                    swap[a], swap[b] = b, a
                    other = wave[np.ix_(swap, swap)]
                    even, odd = (wave + other)/2, (wave - other)/2
                    alpha = 0.5j if arm == "changed" else 0
                    refused.append(np.linalg.norm(odd)**2 * (1 - abs(alpha)**2))
                    wave = even + alpha * odd
        survival = np.linalg.norm(wave)**2
        t = np.vdot(launch, wave)
        cos_space = np.vdot(wave, np.roll(wave, (2, 2), axis=(0, 1))).real
        laws = {
            "dimer_distance": [*[np.sum(abs(wave[gaps == g])**2) for g in range(4)], *refused],
            "translation": [(survival + cos_space)/2, (survival - cos_space)/2, *refused],
        }
        for axis, phase in (("X", 1), ("Y", -1j)):
            laws[axis] = [abs(1+phase*t)**2/4, abs(1-phase*t)**2/4,
                          (survival-abs(t)**2)/2, *(np.array(refused)/2)]
        for reader, probs in laws.items():
            np.testing.assert_allclose(bank[reader]["probabilities"], probs, atol=1e-12, rtol=0)
            assert all(sum(counts) == data["draws_per_station_and_bank"] for counts in bank[reader]["draws"])


def test_first_spatial_exit_has_its_own_denominator():
    bank = json.loads((HERE / "results.json").read_text())["cell"]["first_exterior_read"]
    p = bank["probabilities"]
    for j in range(4):
        assert abs(p[13*j + 12] - (1/16)**j / 64) < 1e-12
        assert abs(sum(p[13*j:13*j+12]) - (1/16)**j * 59/64) < 5e-12
    assert abs(p[-1] - (1/16)**4) < 1e-12


def test_independent_comparison_stocks_leave_the_delivered_pair_separated():
    cell = json.loads((HERE / "results.json").read_text())["cell"]
    p = cell["fresh_stocks_separated_input"]["probabilities"]
    stay = 41/48
    np.testing.assert_allclose(p[:4], [0, 0, stay**12, 0], atol=1e-12)
    np.testing.assert_allclose(p[4:], [(1-stay)*stay**j for j in range(12)], atol=1e-12)
