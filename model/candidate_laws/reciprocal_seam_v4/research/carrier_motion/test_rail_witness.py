"""Single receiver freedom and a two-receiver comparison on the same launch."""

import json
from fractions import Fraction as F

import sympy as sy

from . import rail_witness as rw


def test_replay():
    r = rw.read("rail_witness")
    assert json.loads(json.dumps(rw.make())) == r
    assert len(r["joint_minors"]) == 91
    assert [m["pair"] for m in r["joint_minors"] if m["residue"] is None] == [
        ["BC", "CD"]
    ]


def test_shared_launch_without_annihilator():
    # Compare the original coefficients directly. No row reduction of the measured curves first.
    names, T, _ = rw.tables()
    Y, _ = rw.pilot_space()
    for i, a in enumerate(T):
        assert a.to_DM().rank() == 9
        for j, b in enumerate(T[:i]):
            combined = a.col_join(b).row_join(sy.diag(Y, Y))
            assert combined.to_DM().rank() == (
                12 if names[j] + names[i] == "BCCD" else 15
            )


def test_material_and_exterior():
    z = rw.read("rail_witness")["sharp"]
    names, T, P = rw.tables()
    A = T[names.index("P")][:5, :].col_join(T[names.index("Q")][:5, :])
    measured = rw.decode(z["inputs"])
    w = sy.Matrix(list(map(F, z["unit_l1_witness"])))
    assert sum(map(abs, w)) == 1
    assert (w.T * A).is_zero_matrix
    d = F(z["exterior_distance"])
    assert F(4245, 10**9) < d < F(4246, 10**9)
    assert w.T * measured == sy.Matrix([[0, 0, 0, d]])
    x = sy.Matrix(list(map(F, z["nearest_launch"])))
    assert max(map(abs, measured[:, 3] - A * x)) == d
    assert A * (4 * P[:, 3] / 54) == measured[:, 0]
    assert A * (-4 * P[:, 1] / 54) == measured[:, 1]
    assert A * (4 * (P[:, 3] - P[:, 1]) / 54) == measured[:, 2]
    assert measured[[0, 1, 2, 3, 5, 6, 7, 8], 3].rows == 8
    assert A[[0, 1, 2, 3, 5, 6, 7, 8], :].rank() == 8


def test_all_nine_sharp_distance():
    z = rw.read("rail_witness")["sharp"]["all_nine"]
    names, T, _P = rw.tables()
    A = T[names.index("P")].col_join(T[names.index("Q")])
    y = rw.decode(z["inputs"])
    x = sy.Matrix(list(map(F, z["nearest_launch"])))
    support = [j - 1 + i for i in [0, 9] for j in z["weight_visits"]]
    assert support == z["weight_indices"]
    w = sy.zeros(18, 1)
    for i, v in zip(support, z["unit_l1_witness"], strict=True):
        w[i] = F(v)
    assert sum(map(abs, w)) == 1 and (w.T * A).is_zero_matrix
    d = F(z["exterior_distance"])
    assert F(229648, 10**8) < d < F(229649, 10**8)
    assert F(z["improvement"]) > 540
    assert w.T * y == sy.Matrix([[0, 0, 0, d]])
    assert max(map(abs, A * x - y[:, 3])) == d
    assert d > 8 * F(28, 10**5)
