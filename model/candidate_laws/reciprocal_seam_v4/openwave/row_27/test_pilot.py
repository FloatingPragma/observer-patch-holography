import json
from fractions import Fraction as F

import numpy as np

from . import pilot as p


def test_numeric_and_reciprocal():
    ref = json.loads(p.OUT.read_bytes())
    now = p.read()
    np.testing.assert_allclose(
        now.pop("sharp_no_pilot"), ref.pop("sharp_no_pilot"), atol=1e-10, rtol=0
    )
    assert ref == now
    _, g, _, _, _ = p.c.chart_data()
    ids = [p.SEND, *p.LISTEN]
    for key, rows in ref["spring_weight"].items():
        spring = np.ones(len(g["seams"]))
        spring[p.CONTACT] = float(F(key))
        L = g["curl"].T @ (spring[:, None] * g["curl"])
        q = np.eye(len(L))[:, ids]
        m = 0 * q
        for row in rows:
            m -= L @ q / 3
            q += m / g["area"][:, None] / 3
            x = m[ids, :]
            np.testing.assert_allclose(x, x.T, atol=1e-14, rtol=0)
            np.testing.assert_allclose(
                x[0, 1:], [float(F(s)) for s in row[:2]], atol=1e-14, rtol=0
            )


def test_resolution():
    ref = json.loads(p.OUT.read_bytes())
    err = F(1, 10**6) * 10 * F(239, 119)
    ports = {w: [F(k[2]) for k in rows] for w, rows in ref["spring_weight"].items()}
    assert max(abs(x) for x in ports["0"][:4]) + err < F(3, 100000)
    assert ports["0"][4] + err < -F(3, 100000)
    assert ports["1/2"][3] - err > F(3, 100000)
    assert ports["1"][3] - ports["1/2"][3] > 2 * err
    y = ref["sharp_no_pilot"][3][1]
    assert y * float(F(ref["spring_weight"]["1"][3][1])) > 0.000245
