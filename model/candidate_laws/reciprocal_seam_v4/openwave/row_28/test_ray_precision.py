"""Test the reconstruction against a direct solve and a changed gain."""

import json
import numpy as np
from flint import arb, ctx

from . import ray_precision as r
from . import ten_rays as t

DATA = json.loads(r.SOURCE.read_bytes())


def test_certificate():
    frozen = json.loads(r.OUT.read_bytes())
    assert frozen == r.report()
    cases = frozen["relative_ppm"]
    assert min(v["contraction"][0] for v in cases["1000"].values()) > 0.029
    assert cases["100"]["0"]["contraction"][1] < cases["100"]["-1"]["contraction"][0]
    # Sufficient absolute bound at the input sign scores per copy.
    eps = 2.5e-8
    assert 72 * eps + 68 * eps**2 < 0.02 * 1e-4


def test_direct_and_held():
    with ctx.workprec(160):
        for case in DATA["fields"].values():
            rows = np.array(case["readings"])
            tol = 1e-4
            g, L, K = r.enclose(rows, arb("0.2"), arb("1e-4"))
            for z in (0, 1, -1):
                f = z * tol * (-1.0) ** np.arange(rows.size).reshape(rows.shape)
                a, b, c, _ = t.invert(rows * (1 + f) ** 2 / (1 - f))
                assert K.contains(float(c))
                for i in range(4):
                    assert L[i].contains(float(b[i]))
                    assert all(g[i][j].contains(float(a[i, j])) for j in range(4))
            # The nonlinear arm rescales both readings on each direction.
            # Inflate its decimal budget with an extra 1 ppm.
            bad = rows * (
                1 + t.STEP**2 * np.sum(t.probes()[:, 1:] ** 2, axis=1)[:, None]
            )
            h, _, _ = r.enclose(bad, arb("0.2"), arb("0.000101"))
            assert -g[1][1] / g[0][0] < 1.01
            assert -h[1][1] / h[0][0] > 1.02


def test_reversed_sign():
    # The inversion can return a negative contraction even on timelike data.
    u = t.probes()
    L = np.array([0, 1, 0, 0])
    q = np.sum(u[:, 1:] ** 2, axis=1) - 1
    rows = (1 + t.STEP * np.outer(u @ L, [1, -1])) / (t.STEP**2 * q[:, None])
    with ctx.workprec(160):
        _, _, K = r.enclose(rows, arb("0.2"), arb("1e-4"))
        assert K < 0 and K.contains(-1)
