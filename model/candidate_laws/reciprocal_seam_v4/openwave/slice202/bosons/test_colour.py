"""Independent channel checks and an integer audit of the local colour current."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ....runner import check
from . import colour as m

HERE = Path(m.__file__).with_suffix(".json")
SAVED = json.loads(HERE.read_bytes())


def test_paths_and_replay():
    check(m.report(), SAVED)
    assert [r["BCD"] for r in SAVED["readings"]] == [
        [1358954519, 1358954517, 1358954525],
        [3740016473, 3740016478, 3740016466],
    ]
    assert SAVED["shot"] == 0 and SAVED["seed"] == 2026120202
    assert [tuple(c["rank"] for c in r["contacts"]) for r in SAVED["readings"]] == [
        (38, 3),
        (39, 38),
    ]
    for row in SAVED["readings"]:
        assert row["mean_B"] == SAVED["matter_B"]
        assert row["mean_B"][2] == SAVED["measure_prepare_ceiling"]
        assert np.flatnonzero(np.array(row["mean_B"]) > 0.5).tolist() == list(
            range(4, 12)
        )
        assert np.flatnonzero(np.array(row["mean_B"]) > 0.75).tolist() == [4, 5]
    np.testing.assert_allclose(SAVED["broken_BC_CD"], 1 / 3, atol=1e-12, rtol=0)
    assert abs(SAVED["random_swaps_B"][4] - 13 / 24) < 1e-12


def test_four_bases_and_tight_channel_bounds():
    frame = m.rays()
    gram = abs(frame @ frame.conj().T) ** 2
    np.testing.assert_allclose(
        gram,
        np.kron(np.eye(4), np.eye(3)) + np.kron(1 - np.eye(4), np.ones((3, 3)) / 3),
        atol=1e-14,
    )
    pair = np.stack([np.kron(x, x) for x in frame])
    swap = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
    np.testing.assert_allclose(pair.T @ pair.conj(), np.eye(9) + swap, atol=1e-14)
    diagonal = np.stack([np.diag(row) for row in np.eye(3)])
    for kraus, limit in (
        (diagonal, SAVED["measure_prepare_ceiling"]),
        ((np.eye(3) - diagonal) / np.sqrt(2), SAVED["rank_two_ceiling"]),
    ):
        np.testing.assert_allclose(sum(k.T @ k for k in kraus), np.eye(3), atol=1e-14)
        fidelities = np.sum(
            abs(np.einsum("ai,kij,aj->ak", frame.conj(), kraus, frame)) ** 2, axis=1
        )
        assert abs(fidelities.mean() - limit) < 1e-14


def test_all_input_channel_and_phase_reversal():
    # Apply the tensor transfer to every matrix unit of D, not just the 12 rays.
    u = m.matter()
    v = u.reshape(-1, 3, 3, 3, 9, 3)
    channel = np.einsum("nbcdri,nacdrj->nbaij", v, v.conj()) / 9
    keep = np.einsum("bi,aj->baij", np.eye(3), np.eye(3))
    erase = np.einsum("ba,ij->baij", np.eye(3), np.eye(3)) / 3
    for n, f in enumerate(SAVED["matter_B"]):
        t = (3 * f - 1) / 2
        assert -1e-12 < t <= 1
        np.testing.assert_allclose(
            channel[n], t * keep + (1 - t) * erase, rtol=0, atol=1e-12
        )
    t4 = (3 * SAVED["matter_B"][4] - 1) / 2
    assert t4 == 13 / 16
    # Conjugating the coherent generator keeps fidelity but reverses the current.
    f, _, joint = m.records(u.conj())
    row = SAVED["readings"][0]
    np.testing.assert_allclose(f, row["yes_B"], atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        joint, np.array(row["joint_BC"])[:, ::-1], atol=1e-12, rtol=0
    )


def test_integer_propagation_and_every_held_fidelity():
    # Sharp D=1. Integer real and imaginary numerators with denominator 2^n.
    x = np.eye(27, dtype=np.int64)[:, ::3].reshape(3, 3, 3, 9)
    y = np.zeros_like(x)
    previous = None
    for n in m.STOPS:
        den = 9 * 4**n
        norm = x * x + y * y
        assert norm.sum() == den
        b = Fraction(int(norm[0].sum()), den)
        c = Fraction(int(norm[:, 0].sum()), den)
        # Sum Im rho_(1k,k1), tracing D and the nine bystander settings.
        current = Fraction(int((y[0] * x[:, 0] - x[0] * y[:, 0]).sum()), den)
        if n == 3:
            assert (b, c, current) == (Fraction(1, 2), Fraction(3, 4), Fraction(1, 4))
        if n % 2 == 0 and n:
            assert b == previous
        for row in SAVED["readings"]:
            assert abs(row["mean_B"][n] - float(b)) < 1e-12
            assert abs(row["sharp_C"][n] - float(c)) < 1e-12
            a0, a1 = row["joint_BC"][n]
            assert abs(1.5 * np.sqrt(3) * (a0 - a1) - float(current)) < 3e-12
            if n % 2 == 0 and n:
                assert abs(row["next_B"][n // 2 - 1] - float(b)) < 1e-12
        previous = (b + c) / 2 + current
        edge = 1 - n % 2
        r, t = x.swapaxes(edge, edge + 1), y.swapaxes(edge, edge + 1)
        x, y = x + r + y - t, y + t - x + r
