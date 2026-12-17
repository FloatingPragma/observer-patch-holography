"""Recheck the two simultaneous transfers, controls, archived guard and receipt."""

import json

import numpy as np

from . import channel as c


def test_receipt():
    saved = json.loads((c.HERE / "result.json").read_text())
    new = json.loads(json.dumps(c.run()))
    for key in [
        "all_prepared",
        "calibration_success",
        "two_attempts_per_move",
        "wider_success_probabilities",
    ]:
        np.testing.assert_allclose(saved.pop(key), new.pop(key), atol=1e-13, rtol=0)
    assert new == saved


def test_correlated_messages():
    # Relative phase and arbitrary already-loaded detector rails.
    phase = np.exp(0.381j)
    for b, d, l in [(0, 0, 1), (1, 0, 0), (0, 1, 0)]:
        src = (
            c.ket([0, 1, 0, b, d, 1, 0, l, 0])
            + phase * c.ket([0, 0, 1, b, d, 0, 1, l, 0])
        ) / np.sqrt(2)
        out = c.route(c.MAIN + c.REF, c.CROSS + c.PILOT, src)
        wanted = (
            c.ket([0, b, d, 1, 0, l, 0, 1, 0])
            + phase * c.ket([0, b, d, 0, 1, l, 0, 0, 1])
        ) / np.sqrt(2)
        assert np.linalg.norm(out - wanted) < 1e-13


def test_contrasts():
    assert [r["m_X_Y_Z"] for r in c.probes()] == [
        [1, 0, 0, -1],
        [1, 0, 0, 1],
        [1, 0, -1, 0],
        [0.75, -0.5, -0.5, -0.25],
    ]
    # A population reader misses signed interference when the input is marked.
    for weights in [(0.5, 0.5), (0.25, 0.5)]:
        z = np.array(c.probes()[0]["m_X_Y_Z"])
        x = np.array(c.probes()[1]["m_X_Y_Z"])
        assert np.array_equal((weights[0] * x + weights[1] * z)[1:3], [0, 0])
    assert c.marked() == [[0.75, 0, 0.25, 0], [0.5, 0.25, 0.25, 0]]


def test_pass_control():
    # The scheduled three-site release cannot be replaced by isolated swaps for free.
    f = c.law.Sector([(c.A, c.B), (c.A, c.C)], {c.A: 0, c.B: 0, c.C: 4}, [0, 0])
    hit = sum(
        abs(z) ** 2
        for row, z in zip(f.words, f.evolve(4), strict=True)
        if row[f.owners.index(c.B)] == 4
    )
    assert abs(hit - 0.25) < 1e-13
