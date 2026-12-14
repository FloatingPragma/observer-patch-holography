"""Earliest terminal access, blind echoes and held source predictions."""

import json

import numpy as np

from . import edge_survey as m
from .history_check import compare

E = np.eye(243)
DATA = json.loads(m.OUT.read_bytes())
SWAPS = m.echo.SWAPS
ODD = [(E - E[ix]) / 2 for ix in SWAPS]
V = [E - (1 + 1j) * p for p in ODD]
A, B = V[0] @ V[2], V[1] @ V[3]
M = 3 * ODD[2] + 2 * ODD[3] + 2 * V[2].conj().T @ ODD[3] @ V[2]


def test_preparations_and_exact_change():
    delta = m.direction()
    d = delta[:27, :27]
    eye = np.eye(27)
    assert np.array_equal(d, d.conj().T)
    assert not ((d + 5 * eye) @ (d + 2 * eye) @ (d - 4 * eye) @ (d - 7 * eye)).any()
    # Positive margin from test_edge_calibration using Z < 20.
    assert m.SCALE == 10000 and 7 * 20 * 1000 == 14 * m.SCALE
    assert not m.discard(delta, 2).any()
    assert not m.discard(delta, 4).any()
    assert not m.discard(A @ delta @ A.conj().T, 4).any()
    assert np.trace(delta @ M) == -324
    assert np.trace(B @ A @ delta @ A.conj().T @ B.conj().T @ ODD[3]) == -162
    # Original two arms lose exactly the same coherence under either launch.
    _, plus, minus, marked, *_ = list(m.launches(E / 243))
    contrast = plus[1] - minus[1]
    assert np.array_equal(plus[1] + minus[1], 2 * marked[1])
    assert not m.discard(contrast, 2).any()
    assert not m.discard(A @ contrast @ A.conj().T, 4).any()
    assert np.trace(contrast @ M) == -1


def test_every_one_site_channel_and_first_discriminator():
    def blocks(x, site):
        ids = m.echo.ROWS[site]
        return x[ids[:, None, :, None], ids[None, :, None, :]].reshape(9, -1)

    d = m.direction()
    for i, (sender, receiver) in enumerate(m.LEGS):
        z = d if i == 0 else A @ d @ A.conj().T
        a = blocks(z, sender)
        on = np.isin(np.arange(243), m.echo.ROWS[sender][0]).astype(float)
        gate = E
        for t in range(i + 1, 5):
            gate = (A if t % 2 else B) @ gate
            # A pure receiver ray suffices by common rotation symmetry.
            part = gate[m.echo.ROWS[receiver][0]]
            effect = part.conj().T @ part
            coeff = (a @ blocks(effect, sender).conj().T).reshape(9, 3, 3)
            if t < 4:
                assert np.array_equal(coeff, coeff[:, 0, 0, None, None] * np.eye(3))
                assert np.vdot(effect, z) == 0
            else:
                diff = 2j * z * (on[:, None] - on[None, :])
                assert np.vdot(effect, diff) == (162 if i == 0 else -40.5)


def test_replay_and_delayed_prediction():
    compare(m.read(), DATA, ("slope", "gain", "later_gain", "echo", "phase"))
    prior = json.loads(m.edge.OUT.read_bytes())
    arms = DATA["rows"]
    g = prior["compatible"]["gain"] / m.UNIT
    for name, trial in prior["ends"]["trials"].items():
        assert abs(arms[name]["slope"] - trial["slope"]) <= 1

    def signal(row, leg):
        v = np.array(row["survey"][leg]["phase"]) / m.UNIT
        return v[:, 0] - v[:, 1]

    for family in [("reference", "up", "down"), ("marked", "plus", "minus")]:
        base = arms[family[0]]
        for name in family:
            row = arms[name]
            for leg in range(2):
                z = row["survey"][leg]
                for key in ("gain", "echo"):
                    assert abs(z[key] - base["survey"][leg][key]) <= 1
                assert z["echo"] > m.UNIT * 0.015
                if family[0] == "reference":
                    d = signal(row, leg)
                    assert np.max(abs(d[:-1] - signal(base, leg)[:-1])) < 1e-9
                    assert np.argmax(abs(d)) == 1
            # Predict the held 27-label slope without seeing its frequencies.
            ds = (row["slope"] - base["slope"]) / m.UNIT
            dc = (row["later_gain"] - base["later_gain"]) / m.UNIT
            assert abs(ds - 16 * g * dc / 3) < 2e-10
            assert abs(dc + 3 * (signal(row, 0)[-1] - signal(base, 0)[-1]) / 8) < 2e-10
    assert abs(signal(arms["marked"], 0)[1]) < 1e-10
    assert abs(signal(arms["plus"], 0)[1] + 0.5) < 1e-10
    assert abs(signal(arms["minus"], 0)[1] - 0.5) < 1e-10
    # Real endpoint coherence changes the count-four relation.
    x = np.zeros_like(E)
    x[1, 9] = x[9, 1] = 1
    assert np.trace(x @ M) == -1
    s = m.phase_data(x, 2, 4, 0)
    assert s[-1, 0] - s[-1, 1] == -1
