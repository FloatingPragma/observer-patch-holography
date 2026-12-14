"""Independent six-colour gates on all 729 rows and a source check."""

from fractions import Fraction as F
import json
import numpy as np

from . import letter_mark as m


def test_all_words():
    s = m.s
    words = np.indices((3,) * 6).reshape(6, -1)
    idx = 3 ** np.arange(5, -1, -1)
    start = np.eye(729)[:, idx]
    assert np.array_equal(words[:, idx], np.eye(6))
    data = json.loads(m.OUT.read_bytes())
    assert data == json.loads(json.dumps(m.read(), default=str))
    for r in data["records"]:
        sites = [s.PATH.index(j) for j in r["marked"]]
        # Sum over all actual joint colour readouts on the chosen holders.
        same = (words[sites, :, None] == words[sites, None, :]).all(0)
        x = -start @ start[:, ::-1].T
        delta = (x * same - x)[np.ix_(idx, idx)]
        assert np.array_equal(delta, m.mark(m.REFERENCE, sites) - m.REFERENCE)
        # The common I/729 is preserved by both the pooled read and the pulse.
        v = start
        for k in [1, 3, 0, 2, 4, 1, 3]:
            v = (v + 1j * v[s.SWAP[k]]) / (1 + 1j)
        effect = v[words[1] == 1]
        p = effect.conj().T @ effect
        signed = 1j * (np.eye(6)[2, :, None] - np.eye(6)[2, None, :]) * delta
        assert np.trace(signed @ p) == F(r["signed_291_at_three"])
        initial = delta
        for t in range(10):
            assert m.s.scores(delta, 1 - t % 2)[0].sum() == F(r["Q"])
            gate = s.A if t % 2 == 0 else s.B
            delta = gate @ delta @ gate.conj().T
        if len(sites) == 3:
            assert np.array_equal(initial, delta)
            assert not initial[:3, :3].any() and not initial[3:, 3:].any()


def test_prices():
    # At the first stop only the 23 coherence can enter a triple.
    for row in m.read()["records"]:
        assert row["Q"] == (-2 if 481 in row["marked"] else 0)
        assert row["passive_288_at_four"] == F(
            (481 in row["marked"]) - (483 in row["marked"]), 8
        )
        for j, value in enumerate(row["letters"], 1):
            weight = 6 * (4 * j * j - 1)
            # Two equal central slopes, ln 2 per four sign units,
            # three score units on a non-successor.
            assert value == F(-3 * weight, 4 * 2400 * j) * row["Q"]
