"""Independent contact replay, two-sweep response and all-component checks."""

import json

from flint import fmpz_mat
import numpy as np
from scipy.linalg import expm

from . import fold_action as f, neutral_balance as n, neutral_stress as stress


def walk(x):
    y = n.ID
    for step, j in enumerate((*range(5), *reversed(range(5)))):
        u = x + (-1) ** j * (-0.5 if step < 5 else 0.5)
        if step == 9:
            u = 2 * x
        y = (n.ID - (2j * u / (1 + 1j * u)) * n.P[j]) @ y
    return y


def test_regular_point_and_failure_away_from_it():
    assert f.certificate() == (-16384 - 49152j, 393216 - 262144j)
    assert np.array_equal(walk(0.5), n.F)
    h = 1e-6
    np.testing.assert_allclose(
        1j * n.F.conj().T @ (walk(0.5 + h) - walk(0.5 - h)) / (2 * h),
        n.Q,
        rtol=0,
        atol=1e-8,
    )
    shifted = walk(0.4)
    assert np.linalg.norm(shifted @ n.F - n.F @ shifted) > 0.08


def test_one_clock_for_all_gains():
    a, b, c = f.modes()
    launch = a - 12 * b + 15 * c
    yes = stress.letter(2)
    v = np.stack([a, b, c])
    np.testing.assert_array_equal(
        v.conj() @ yes @ v.T, [[10, 0, -6], [0, 28, -8], [-6, -8, 18]]
    )
    np.testing.assert_array_equal(v.conj() @ v.T, np.diag([20, 56, 36]))
    for index in (10792, 10972, 11152, 10972, 10792):
        assert launch.conj() @ yes @ launch == index
        for gate in (n.B, n.A):
            launch = gate @ launch
    for t in (-7, 0.05, 0.4, 1.1, 18.0):
        evolved = expm(-1j * t * n.Q) @ (a - 12 * b + 15 * c)
        h = (evolved.conj() @ yes @ evolved).real
        assert h <= 10792 + 1e-7
        np.testing.assert_allclose(
            h - 10792,
            180 * (1 - np.cos(4 * t) - 16 * (1 - np.cos(t))),
            rtol=0,
            atol=1e-7,
        )


def test_native_counts_and_rank():
    psi = n.ID[:, 6]
    assert n.WORDS[6] == (0, 4, 0, 4, 4, 0)
    # Check the integer interventions against the exchange Hamiltonian.
    turns = [expm(-0.5j * np.pi * p) for p in n.P]
    known = f.rates(psi)
    for sweep in range(2):
        for slot in range(9):
            for arm in range(2):
                v = psi
                for period in range(2):
                    for s, j in enumerate((0, 1, 2, 3, 4, 3, 2, 1, 0)):
                        if s in (1, 3, 4, 6, 8):
                            v = turns[j] @ v
                        if period == sweep and slot == s:
                            v = np.linalg.matrix_power(turns[j], 1 + 2 * arm) @ v
                np.testing.assert_allclose(
                    abs(v) ** 2, known[sweep, slot, arm], rtol=0, atol=1e-13
                )
    receipt = f.receipt()
    assert json.loads(f.OUT.read_text()) == receipt
    block = receipt["training_040440"]
    assert block["minor"] == -141972480000
    inv = 256 * fmpz_mat([row[1:] for row in block["eight_by_nine"]]).inv()
    assert max(sum(abs(inv[i, j]) for j in range(8)) for i in range(8)) < 84


def test_general_shift_and_prediction():
    d = f.parts()
    q, current, pressure = stress.frame(1)
    assert np.array_equal(f.local(d), q)
    # The terminal word test sees the full operator commutation, including phases.
    assert np.array_equal(np.tensordot(f.RATES, d, axes=1), n.Q)
    assert not np.any(n.pull(n.F, n.Q) - n.Q)
    psi = (n.ID[:, 1] + 1j * n.ID[:, 5]) / np.sqrt(2)
    term = n.F @ n.F
    direct = 2 * ((term @ psi).conj() * (-1j * term @ n.Q @ psi)).real
    for rates in f.slopes(f.rates(psi)):
        np.testing.assert_allclose(f.RATES @ rates, direct, rtol=0, atol=1e-13)
    held = f.hold()
    assert held["held"] == held["predicted"] == 0.25
    assert held["all"] == [0.625, 0.625]
    assert held["active_only"] == [0.125, 0.25]
    assert held["no_end_correction"] == [0.625, 0.5]
    assert f.pressure(1)["nine"] == f.pressure(-1)["nine"]
    for sign in (1, -1):
        v = (n.ID[:, 0] + sign * ((1 - 1j) * n.ID[:, 1] - 1j * n.ID[:, 5])) / 2
        np.testing.assert_array_equal(v.conj() @ current @ v, [-0.125, 0, 0, 0, 0.125])
        np.testing.assert_array_equal(
            v.conj() @ pressure[2:4] @ v, [0.125 + sign * 0.25] * 2
        )
        assert f.pressure(sign)["p34"] == 0.5 - sign * 0.25
        assert f.pressure(sign)["p23_after"] == (15 + 4 * sign) / 64
