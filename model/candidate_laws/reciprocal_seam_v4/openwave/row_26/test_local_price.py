"""Independent simulation of retained measurements on the six-holder guide."""

from itertools import product
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import local_price as lp


def test_physical_readout():
    names = (1370901816, 1370901768, 1370899716, 1370899719, 1370899718, 1370899724)
    s = Sector(
        [(names[i], names[i + 1]) for i in (1, 3, 0, 2, 4)],
        dict(zip(names, (0, 4) * 3)),
        [-1] * 5,
    )
    assert s.layers == ((0, 1), (2, 3, 4))
    perm = [s.words.index(tuple(w[names.index(i)] for i in s.owners)) for w in lp.WORDS]
    gates = [expm(-1j * s._generator(g))[np.ix_(perm, perm)] for g in s.layers]
    for site in (2, 5):
        tag = np.array([w[site - 1] // 4 for w in lp.WORDS])
        for count in (4, 5):
            yes = lp.SHORT if count == 4 else lp.FAIR
            expected = lp.histories(site, range(count))
            for n, seq in enumerate(product((0, 1), repeat=count)):
                if count == 5:
                    a, b, c, d, e = seq
                    assert (n in yes) == (d != a if a != b else a == c and a != e)
                op = np.eye(20)
                for t, v in enumerate(seq):
                    if t:
                        op = gates[(t - 1) % 2] @ op
                    op[tag != v, :] = 0
                np.testing.assert_allclose(
                    op.conj().T @ op, expected[n], rtol=0, atol=1e-13
                )


def test_fixed_schedules_and_controls():
    d = lp.receipt()
    assert d["schedules"] == {
        "0123": [260, 0],
        "0124": [32, 0],
        "0134": [8, 0],
        "01234": [None, 8],
    }
    saved = json.loads(lp.OUT.read_text())
    assert d["schedules"] == saved["schedules"]
    s = saved["samples"]
    for row in s["rows"]:
        r1, r2, skip = row["panels"]
        assert abs(r1["change"] - r2["change"]) < 1e-13
        for p in row["panels"]:
            lo, hi = p["yes"]
            assert (
                abs((hi - lo) / s["copies"] - p["change"]) < s["simultaneous_99_error"]
            )
        if row["arm"] == "R":
            assert r1["change"] > 0 > skip["change"]
            assert abs(skip["change"] + 91 / (128 * 2048)) < 1e-14
        if row["arm"] == "N":
            assert abs(r1["change"]) < 1e-13
