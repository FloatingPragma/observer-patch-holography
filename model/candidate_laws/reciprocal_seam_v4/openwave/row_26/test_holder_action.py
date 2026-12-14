"""Check the local variation before projecting onto any colour sector."""

from itertools import product
import json
import numpy as np

from . import action_probe as action, holder_action as h


def contract(index, shifts):
    """Trace the double pass, with independently shifted arguments."""
    terms = {tuple(range(7)): 1}
    for d in (1, -1):
        for j in range(6)[::d]:
            arg = (1 + d * (-1) ** j) // 2 + shifts.get((d, j), 0)
            out = {}
            for w, v in terms.items():
                x = list(w)
                x[6], x[j] = x[j], x[6]
                out[tuple(x)] = out.get(tuple(x), 0) + v
                if arg:
                    out[w] = out.get(w, 0) + 1j * arg * v
            terms = out
    trace = np.zeros(720, complex)
    for w, v in terms.items():
        word = tuple(w[6] if t == 6 else t for t in w[:6])
        trace[index[word]] += v * (3 if w[6] == 6 else 1)
    return trace


def test_all_words():
    t, basis = action.traced(6)
    index = {p: j for j, p in enumerate(basis)}
    mul = action.table(basis)
    eye = np.eye(1, 720, dtype=complex)[0]
    # Reversing the six addresses gives the same unperturbed polynomial.
    assert np.array_equal(t, t[:, mul[-1, mul[:, -1]]])
    assert np.array_equal(t[0], contract(index, {}))
    swaps = []
    for j in range(5):
        p = list(range(6))
        p[j], p[j + 1] = p[j + 1], p[j]
        swaps.append(mul[index[tuple(p)]])

    def turn(v, j, z):
        return v + 1j * z * v[swaps[j]]

    for j in (2, 4):
        # Both sides are separately affine in four variables. Two
        # evaluations in each certify the polynomial on the full domain.
        for a, b, c, d in product((0, -1), repeat=4):
            shifts = {(1, j): a, (1, j + 1): b, (-1, j + 1): c, (-1, j): d}
            v = (3 + 1j) * eye
            v = turn(turn(v, j - 1, 1 + a), j, b)
            v = turn(v, 5 - j, 1)  # other A contact
            v = turn(turn(v, j, 1 + c), j - 1, d)
            for k in (0, 2, 4):
                if k != j:
                    v = turn(v, k, 1)
            np.testing.assert_array_equal(contract(index, shifts), v)

    # At the reflecting end check only the two first derivatives. For
    # either pass the numerator is quadratic, so this difference is exact.
    scalar = t[0].sum()
    f = t[0] / scalar
    for direction in (1, -1):
        plus, minus = [
            contract(index, {(direction, j): z for j in (0, 1)}) for z in (1, -1)
        ]
        derivative = (plus - minus) / 2
        lhs = 1j * (derivative - derivative.sum() * f)
        side = mul[:, swaps[0][0]] if direction == 1 else swaps[0]
        np.testing.assert_array_equal(lhs, t[0] - t[0, side])


def test_measurements():
    data = h.read()
    assert data == json.loads(h.OUT.read_bytes())
    assert data["minor"] == -(2**22)
    cases = data["cases"]
    for name in ("outer", "dephased"):
        row = cases[name]
        assert row["active_A"] == row["active_B"] == row["omit_active"] == 32
        assert row["ordinary"] == 32 and row["flux"] == 0
    assert [cases[k]["energy"] for k in ("outer", "dephased")] == [112, 96]
    assert [cases[k]["both_offsets"] for k in ("outer", "dephased")] == [24, 32]
    assert [cases[k]["flux"] for k in ("plus_i", "minus_i")] == [0, 96]
