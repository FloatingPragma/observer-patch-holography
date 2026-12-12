"""Independent charge, work and meter checks."""

from fractions import Fraction as F
import json
import numpy as np
from scipy.integrate import quad
from . import study as s

R = json.loads((s.HERE / "result.json").read_bytes())


def test_receipt():
    s.check(s.run(), R, {}, floats=s.ROUNDING)


def test_bridge_balance():
    t, m, D, f, _ = s.old.base.chart()
    r, w = s.old.CASES[1]
    g = m.graph
    assert set(g[12]) == {16}
    k = t.seams.index((12, 16))
    assert not np.any(f.c[k]) and np.linalg.norm(f.write[:, k]) < 1e-12
    for first in (0, 1):
        for second in (0, 1):
            q = np.zeros(80)
            q[[46, 47, 41, 43, 51, 52]] = 1
            q[[48 if first else 44, w if second else 40]] = -3
            for charged in (0, 1):
                q[16], q[46] = charged, 1 - charged
                initial = np.linalg.pinv(D) @ q
                assert abs(initial[k]) < 1e-10
                after = initial.copy()
                after[k] += charged
                moved = q.copy()
                moved[12], moved[16] = q[16], q[12]
                np.testing.assert_allclose(D @ after, moved, atol=1e-12)
                assert abs(after @ after - initial @ initial - charged) < 1e-10


def test_pointer_integrals():
    sigma = float(F(R["sigma"]))

    def readout(x, v):
        return np.exp(-(((x - v) / sigma) ** 2) / 2) / (sigma * np.sqrt(2 * np.pi))

    def plus(a, b):
        x = quad(lambda y: np.sqrt(readout(y, a) * readout(y, b)), -2, 2)[0]
        return (1 + x) / 2

    assert abs(plus(0, 1 / 18) - R["field"]["calibration"]) < 1e-9
    assert abs(plus(-1 / 18, 1 / 18) - R["field"]["opposite"]) < 1e-9
    assert (
        abs(1 - quad(lambda x: readout(x, 0), -1 / 36, 1 / 36)[0] - R["field"]["miss"])
        < 1e-9
    )
    for row in R["alternatives"]:
        for rec in row["responses"]:
            x = float(F(row["upper"]) * rec["strokes"])
            assert abs(plus(-x, x) - rec["gaussian_plus"]) < 1e-9
            assert abs(x - rec["bin"] / 18) <= 1 / 36
            assert rec["sharp_plus"] == (0.5 if rec["bin"] else 1)


def test_coarse_limit():
    d = R["requirement"]
    g = F(608, 3507) - F(616, 1000000) - F(1, 6)
    assert abs(float(g) - d["threshold"]) < 1e-9
    z = F(17, 2500)
    assert z > F(608, 3507) - F(1, 6)
    assert 4 * z < 1 / 36 and 5 * g > 1 / 36
    assert abs(float(g - F(1, 180)) - d["guarantee"][1]) < 1e-9
    assert R["alternatives"][1]["first_order"][1] < 0
    # The ceiling is attained by two real, overlapping binary pointer amplitudes.
    psi = np.sqrt([0.95, 0.05])
    assert abs(0.25 * np.linalg.norm(psi + psi[::-1]) ** 2 - d["max_plus"]) < 1e-9
