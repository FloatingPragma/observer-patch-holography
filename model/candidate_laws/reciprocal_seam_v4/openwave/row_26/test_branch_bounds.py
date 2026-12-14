import numpy as np
import pytest

from . import branch_bounds as b
from . import boundary_signals as s


def test_integer_certificate_and_wrong_witness():
    data = b.read()
    rebuilt = b.check(b.generate())
    for key in ("B", "xy", "ranks"):
        assert rebuilt[key] == data[key]
    # The same witness must not authenticate a neighbouring spectral label.
    data["witness"][0]["z"][0] += 100
    with pytest.raises(AssertionError):
        b.check(data["witness"])
    data = b.read()
    data["witness"][2]["v"] = data["witness"][3]["v"]
    with pytest.raises(AssertionError):
        b.check(data["witness"])


def test_independent_three_colour_projection_and_priority():
    d = b.read()
    states, ranks = s.lines()
    assert ranks.tolist() == d["ranks"]
    _, (a, g) = s.sr.inputs()
    multipliers = np.einsum("ijk,kj->i", states, g @ a)
    targets = np.array([complex(*w["z"]) for w in d["witness"]]) / d["witness_unit"]
    np.testing.assert_allclose(multipliers, targets, rtol=0, atol=2e-11)
    rates = np.array([s.sr.branch_meter(q)[1] for q in states])
    odd = np.array([3 - 4 * s.sr.repeats(q, (a, g))[[0, 2], 0] for q in states])
    for raw, key in ((rates, "B"), (odd, "xy")):
        np.testing.assert_allclose(
            raw, np.array(d[key]) / d["scale"], atol=5.1e-10, rtol=0
        )
    # Reversing the middle contact order changes the middle-branch table.
    rev = np.arange(243).reshape((3,) * 5).transpose(0, 3, 2, 1, 4).ravel()
    flipped = np.array([s.sr.branch_meter(q[np.ix_(rev, rev)])[1] for q in states])
    assert abs(flipped - rates).max() > 0.01
