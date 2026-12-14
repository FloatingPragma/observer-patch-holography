import json
import numpy as np

from . import nested_stress as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_replay_and_fourth_power_intervals():
    compare(m.read(), DATA, ("baseline", "differences"))
    assert DATA["repeat_gain_norm"] < 34.516
    for name, lo, hi in [("weak", 1.55, 1.58), ("second", 2.10, 2.36)]:
        x, y, price, i, o, _, _ = np.array(DATA["differences"][name]) / m.UNIT
        assert abs(price - np.pi / 2 * (x + y)) < 3e-10
        s = m.src.o.patch.prepare()[0]
        assert abs(i - 2 * s * (x + 6 * y) / 7) < 2e-10
        assert lo**4 * (i + 0.00001) < o - 0.00007
        assert hi**4 * (i - 0.00001) > o + 0.00007
        if name == "second":
            assert price < -0.00049 and o > 0.00143


def test_same_action_histograms_and_separate_modular_reader():
    states, (a, b) = m.src.inputs()
    rho = states["reference"]
    y = m.direction()
    for sign in (1, -1):
        trial = rho + sign * y / m.DEN
        assert abs(np.trace(trial) - 1) < 1e-12
        assert np.linalg.eigvalsh(trial).min() > -1e-13
    assert np.linalg.norm(b @ a @ y @ a.conj().T @ b.conj().T - y) < 1e-10
    delta = 2 * y / m.DEN
    assert 0.00052217 < np.trace(delta @ m.src.whole_meter(rho)).real < 0.00052219
    for z in (delta, a @ delta @ a.conj().T):
        for j in (0, 1):
            assert np.linalg.norm(m.src.o.region(z, j, 4)) < 1e-13
    gap = (
        np.array(DATA["differences"]["plus"]) - DATA["differences"]["minus"]
    ) / m.UNIT
    np.testing.assert_allclose(
        gap, [0, 0, 0, 0, 0.0005221798, -0.00013125, -0.000075], rtol=0, atol=1e-10
    )


def test_exact_odd_history_in_plane():
    # Pull the second sign back through ABA, then project the first.
    swap = m.src.o.swaps(2)
    odd = [(np.eye(32) - swap(i, i + 1)) / 2 for i in range(4)]
    effect = odd[1]
    for k in (0, 1, 0):
        for i in (k, k + 2):
            gate = np.eye(32) - (1 + 1j) * odd[i]
            effect = gate.conj().T @ effect @ gate
    assert np.trace(m.direction(2) @ odd[2] @ effect @ odd[2]) == -7.5
    assert sum(abs(c) * 2 * 4 ** ((i + 1) // 2) for i, c in enumerate(m.COEFF)) < 2**40
