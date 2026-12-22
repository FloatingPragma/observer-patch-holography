from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_05.stationary_current import (
    measure,
)
from model.candidate_laws.mamenas_visser.openwave.row_05.stationary_current.orbital import (
    exact_tape,
)


def test_physical_joint_word_trace_distance_matches_rational_orbit():
    data = measure.instruments()
    tape = data["boundary"] + data["inside"]
    expected = exact_tape(tape)
    stocks = [
        [(w, psi[None, :]) for w, _, psi in measure.components(data, "boundary", hand)]
        for hand in (1, -1)
    ]
    for t in range(4):
        distance = 0.0
        for word in range(2**t):
            diff = sum(
                (-1) ** k * w * np.outer(bank[word], bank[word].conj())
                for k, panel in enumerate(stocks)
                for w, bank in panel
            )
            norm = np.abs(np.linalg.eigvalsh(diff)).sum() / 2
            if word:
                assert norm < 2e-13
            reduction = np.trace(diff.reshape(27, 3, 27, 3), axis1=0, axis2=2)
            np.testing.assert_allclose(reduction, 0, rtol=0, atol=2e-14)
            distance += norm
        np.testing.assert_allclose(
            distance**2, float(expected[t][1]), rtol=0, atol=1e-12
        )
        branches = data["native"][tape[t]]
        stocks = [
            [
                (w, np.stack([bank @ k.T for k in branches], axis=1).reshape(-1, 81))
                for w, bank in panel
            ]
            for panel in stocks
        ]
    assert expected[3][1] == Fraction(0)


def test_purity_witness_on_an_entangled_source_and_spectator():
    rng = np.random.default_rng(19)
    v = rng.normal(size=81) + 1j * rng.normal(size=81)
    v /= np.linalg.norm(v)
    rho = np.outer(v, v.conj())
    data = measure.instruments()
    meter = np.kron(data["cycle"][1] - data["cycle"][2], np.eye(3))
    for edge in data["inside"]:
        ks = data["native"][edge]
        swap = 2 * ks[0] - np.eye(81)
        commutator = rho @ swap - swap @ rho
        after = measure.step(rho, ks)
        lost = np.vdot(rho, rho).real - np.vdot(after, after).real
        np.testing.assert_allclose(
            lost, np.vdot(commutator, commutator).real / 4, rtol=0, atol=1e-12
        )
        assert np.vdot(meter, rho).real ** 2 <= 48 * lost


def test_same_verifier_distinguishes_denominator_change():
    results = json.loads((Path(__file__).parent / "crossed.json").read_bytes())
    v = results["entries"]["boundary/2"]["verifiers"]["1"]["law"]
    p, q = v["per_hand"]
    np.testing.assert_allclose(p["joint"], q["joint"], atol=1e-10, rtol=0)
    np.testing.assert_allclose(p["selected"] - q["selected"], 1 / 3, atol=1e-9, rtol=0)
    assert p["selected_spin"] - q["selected_spin"] > 0.0047
    assert (
        results["entries"]["erased/12"]["verifiers"]["1"]["law"][
            "positive_minus_negative"
        ]["selected_spin"]
        == 0
    )
