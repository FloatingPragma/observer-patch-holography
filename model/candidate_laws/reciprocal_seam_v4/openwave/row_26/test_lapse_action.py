"""Direct dyadic and terminal checks of the nonuniform lapse comparison."""

import json

import numpy as np

from . import lapse_action as m


def test_marked_control_exact():
    # Five-site qutrit basis. Unnormalised integer columns, dyadic turns.
    def p(v, j):
        return (v - v.reshape((3,) * 5 + (-1,)).swapaxes(j - 1, j).reshape(v.shape)) / 2

    def t(v, j):
        return v - (1 + 1j) * p(v, j)

    def sign(v, j):
        return v.conj().T @ p(v, j)

    # Unread parity, booked swap, and suppression only in a control.
    w = np.eye(243)
    native = t(t(w, 1), 3)
    marked = sign(p(native, 3), 2) + sign(native - p(native, 3), 2)
    booked = sign(t(w - 2 * p(w, 3), 1), 2)
    assert np.array_equal(2 * marked - booked, sign(t(w, 1), 2))

    v = np.stack(m.clock.launches(), axis=1)
    x = np.array([[0, 0, 0], [0, 6, 2], [0, 2, 4]])
    y = np.diag([0, 10, 10]) - x
    assert np.array_equal(v.T @ marked @ v, np.diag([0, 5, 5]))
    assert np.array_equal(v.T @ (booked - marked) @ v, np.zeros((3, 3)))
    for step in (0, 1):
        assert all(np.array_equal(sign(v, j), x) for j in (1, 4))
        assert all(np.array_equal(sign(v, j), y) for j in (2, 3))
        q = [2 * x]
        for left in (1, 2, 3):
            a = left + (left + 1 + step) % 2
            b = 2 * left + 1 - a
            q.append(sign(v, a) + 2 * sign(t(v, a), b))
        q.append(2 * x)
        assert np.array_equal(q, [2 * x, 2 * x + y, x + 2 * y, 2 * x + y, 2 * x])
        assert np.array_equal(sum(q), 18 * np.diag([0, 5, 5]) - 5 * y)
        v = t(t(v, 1 + step), 3 + step)
    assert np.array_equal(v, np.stack(m.clock.launches(), axis=1) * [1, -1, -1])


def test_measured_and_withheld():
    data = json.loads(m.OUT.read_bytes())
    assert m.read() == data
    unit = data["unit"]
    cases = data["trials"]
    ref = cases["reference"]
    s = m.regional.f.st.src.o.patch.prepare()[0]
    for name, trial in cases.items():
        y3, y2, mark, book = 3 - 4 * np.array(trial["central_repeats"]) / unit
        x = 4 * mark - 2 * book - y2
        x_test = 3 - 4 * np.array(trial["outer_repeats"]) / unit
        if name == "unsteady":
            assert abs(x - x_test[0]) > 0.56
            continue
        if name == "reference":
            assert abs(2 * mark - y2 - x_test[0]) > 0.056
        assert max(abs(x - x_test)) < 2e-9
        local = np.array(trial["local"]) / unit
        response = np.array([x, x + y2, y2 + y3, y3 + x, x])
        assert max(abs(response + x - local)) < 4e-9
        slope = (
            s
            / m.regional.BUDGET
            * m.regional.TICKETS
            @ (response + x - np.array(ref["local"]) / unit)
        )
        assert max(abs(slope - np.array(trial["entropy_slopes"]) / unit)) < 2e-9
    row, rival = cases["X"], cases["rival"]
    assert row["central_repeats"][:2] == rival["central_repeats"][:2]
    assert (rival["central_repeats"][2] - row["central_repeats"][2]) / unit > 0.04166
    assert (
        abs(
            (row["entropy_slopes"][0] - rival["entropy_slopes"][0]) / unit - 2 * s / 190
        )
        < 1e-10
    )
    assert (row["entropy_slopes"][0] - rival["entropy_slopes"][0]) / unit > 0.00579
