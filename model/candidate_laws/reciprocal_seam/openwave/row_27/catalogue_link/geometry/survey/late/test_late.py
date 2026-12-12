"""Direct phase inversion, free age and response controls."""

from cmath import phase, exp
from fractions import Fraction as Q
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey.late import (
    read as r,
)


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_quadratures():
    data = json.loads((r.HERE / "readings.json").read_bytes())
    for arm in data["setups"]:
        a, b = arm["writes"]
        for v in [0.95, 1]:
            for d in (a, b):
                for x in [-4, 2, 1 / 9]:

                    def read(preload):
                        g = v * exp(-1j * (2 * d * (x + preload) + 1) / 108)
                        p, q = (1 - g.real) / 2, (1 - g.imag) / 2
                        return complex(1 - 2 * p, 1 - 2 * q)

                    assert abs(phase(read(1) / read(0)) + d / 54) < 1e-14
                    assert abs(phase(read(-b / 171) / read(0)) - d * b / 9234) < 1e-14
        assert Q(arm["remote"][1]) == Q(a * b, 9234)


def test_free_counts():
    p, _, _ = r.s.bridge.direction.prepare()
    C = r.s.bridge.paths.r.incidence(p)
    x = np.zeros(len(C))
    x[6] = 1.5
    unit = C[:, 0] - C[:, 1]
    for h in [1 / 3, 1 / 6]:
        # Compare a finite truncation and an extra positive exterior coupling.
        for closure in (0, 1):
            K = (C * (6 / np.array(p["corners"]))) @ C.T
            K[-1, -1] += closure
            c = 2 - h * h * (K @ unit)[0]
            assert abs(c - (4 / 3 if h == 1 / 3 else 11 / 6)) < 1e-14
            prev, now = x, x
            z = []
            for _ in range(32):
                z.append(now[0] - now[7])
                prev, now = now, 2 * now - prev - h * h * (K @ now)

            def dc(k, i):
                return (z[i] - k * z[i + 1] + z[i + 2]) / (2 - k)

            assert max(abs(dc(c, i) - 0.25) for i in range(30)) < 2e-13
            assert abs(dc(c - 0.05, 0) - 0.25) > 1e-3
