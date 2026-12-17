"""Independent checks on clock extension and two-site spectral weights."""

import json
from fractions import Fraction
from math import log, pi

import numpy as np
import pytest

from ...dynamics import Sector
from . import rail_rate as r
from .rail_motion import read
from .rail_transfer import unpack


def test_full_commutant_by_direct_matrix_rank():
    saved = read("rail_rate")
    assert saved == r.make()
    for name, panel in saved["panels"].items():
        obj = read("rail_transfer")["panels"][name]
        assert panel["ordered_ranks"] == [[1, 8]]
        assert panel["closest_excluded"][-1] > 0.0575
        assert panel["observed_ratio_upper"] < 160
        assert panel["min_ratio_lower"] > 1.19e17
        U = unpack(obj["operator"])
        z, T = np.linalg.eig(U)
        ix = np.argsort(-abs(T[0]))
        T = T[:, ix]
        w = abs(T[0]) ** 2

        def modular(x, basis=T, step=panel["alternative_step"]):
            return (basis * np.exp(1j * step * np.log(x))) @ basis.conj().T

        def heis(V):
            return np.kron(V.T, V.conj().T)

        # column-major vec(V^* A V) = (V^T tensor V^*) vec(A).
        D = heis(U) - heis(modular(w).conj().T)
        assert np.linalg.matrix_rank(D, tol=1e-7) == 121 - 13
        alt = np.array(panel["alternative_weights"])
        np.testing.assert_allclose(heis(U), heis(modular(alt).conj().T), atol=1e-9)
        np.testing.assert_allclose(np.sort(abs(z)), 1, atol=1e-10)


def test_launch_response_and_transfer_reference_on_actual_sector():
    work = json.loads(r.SOURCE.read_bytes())
    names = dict(zip(work["order"], read("rail_rate")["source"]["guide"], strict=True))
    for case, got in zip(work["cases"], read("rail_rate")["work"], strict=True):
        for n, contact in enumerate(work["contacts"]):
            edge = tuple(names[t] for t in contact)
            labels = dict(zip(edge, [(5, 1), (1, 5)][n], strict=True))
            s = Sector([edge], labels, [int(case["launch"][n])])
            levels, b = np.linalg.eigh(s.hamiltonian)
            w = abs(b[0]) ** 2
            answer = got["launch"][n]
            gap = log(w[0] / w[1])
            assert answer["modular_gap"][0] <= gap <= answer["modular_gap"][1]
            angle = levels[1] - levels[0]
            assert answer["phase_magnitude"][0] <= angle <= answer["phase_magnitude"][1]
            assert abs(angle) < pi
            if n == 0:
                assert (
                    abs(np.sinh(gap / 2) * pi / 4 - float(Fraction(case["work"])))
                    < 1e-12
                )
            for phase in case["inputs"]:
                pair = Sector([edge], labels, [int(phase[n])])
                trial = np.column_stack([pair.evolve(k) for k in range(4)])
                np.testing.assert_allclose(
                    trial @ trial.conj().T / 4, np.eye(2) / 2, atol=1e-12
                )
                assert abs(trial[0, 2]) < 1e-12
                labels = {edge[0]: labels[edge[1]], edge[1]: labels[edge[0]]}


def test_only_hops_cannot_identify_sign_and_unresolved_input_stops():
    x, y, z = read("rail_rate")["work"]
    assert x["launch"][0]["modular_gap"][1] < 0 < z["launch"][0]["modular_gap"][0]
    assert y["launch"][0]["signed_step_if_resolved"] is None
    np.testing.assert_allclose(x["second_visit"], z["second_visit"], atol=1e-12)
    with pytest.raises(ValueError):
        r.infer(0, 0.5, 1e-8)
    with pytest.raises(ValueError):
        r.infer(0.98, 0.02, 1e-5)
