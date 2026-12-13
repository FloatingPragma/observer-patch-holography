"""Independent local matrices and aperture checks for the charge relay."""

import cmath
import json
from math import sqrt
import numpy as np
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.relay import (
    measure as r,
)

DATA = json.loads(r.OUT.read_bytes())


def test_replay():
    assert r.run() == DATA


def test_local_splitter_branches():
    x = sp.Matrix([[0, 1], [1, 0]])
    s = (sp.eye(2) - sp.I * x) / sp.sqrt(2)
    for a, b in ((0, 0), (1, 1), (1, 0), (0, 1)):
        z = sp.diag((-1) ** a, (-1) ** b)
        assert sp.simplify(s * z * s.H * z) == (-sp.I * x if a != b else sp.eye(2))
    # Replay symbolically with the location label only after checking
    # the charged tag never visits a second negative.
    for setting, cases in DATA["panels"].items():
        for case in cases.values():
            code = dict(zip(DATA["route"], case["initial"], strict=True))
            code.update({667: 0, 690: int(setting[0]), 689: int(setting[1])})
            for moves in (False, True):
                tags = {i: i for i in code}
                flux = [0] * 9
                stars = 0
                for command in DATA["sequence"].split():
                    k = int(command[0])
                    i, j = DATA["links"][k]
                    a, b = tags[i], tags[j]
                    if command.endswith("*"):
                        assert (664 in (a, b)) == (stars == 0 or moves)
                        stars += 1
                        if not moves:
                            continue
                    flux[k] += r.q.Q[code[b]] - r.q.Q[code[a]]
                    tags[i], tags[j] = b, a
                assert stars == 6
                assert [code[tags[i]] for i in DATA["route"]] == case[
                    "final" if moves else "initial"
                ]
                assert flux == ([1, 1, 1, 1, -1, 2, 1, -1, 1] if moves else [0] * 9)
                assert (
                    abs(
                        sum(r.q.Q[code[tags[i]]] for i in code)
                        - sum(r.q.Q[v] for v in code.values())
                    )
                    == 0
                )


def test_clock_and_order():
    def decode(prob):
        return complex(*(2 * p - 1 for p in prob))

    for setting, cases in DATA["panels"].items():
        for case in cases.values():
            t = sum(map(int, setting)) / 2
            for key, lag in (
                ("after_27", 0),
                ("half_gain", 3 / 8),
                ("half_plus_clock", 3 / 4),
                ("selective", 3 / 4),
            ):
                assert abs(decode(case[key]) - cmath.exp(1j * (t - lag))) < 2e-12
            assert decode(case["marked"]) == 0j
            # A separately calibrated half exposure at 664 would distinguish
            # zero and 1/12 with the same stationary electric action.
            phase = cmath.phase(
                decode(case["half_plus_clock"]) / decode(case["half_gain"])
            )
            assert abs(phase / (-4.5) - 1 / 12) < 1e-11
    # A uniform shift changes neither branch comparison, even above a vacancy.
    for p in DATA["panels"].values():
        for v in p.values():
            for price in ((0, 3, 9, 5, 7, 1), (0, 8, 14, 10, 12, 6)):
                assert sum(price[i] for i in v["initial"]) == sum(
                    price[i] for i in v["final"]
                )


def test_electric_pilot():
    # Independent 64-point quadrature, displaced field and an unknown offset.
    u, weights = np.polynomial.hermite.hermgauss(64)
    for bank in DATA["calibration"]["banks"]:
        for key, g in (("regular", 1 / 108), ("half", 1 / 216)):
            q = bank["exchange"]
            assert abs(g - bank[key]["estimate"]) < 1e-9
            for base in (-1, 3.75):
                z = []
                for i, sign in enumerate((1, -1)):
                    e = base + sqrt(2 * bank["variance"]) * u + sign
                    z.append(
                        weights @ np.exp(-1j * g * ((e + q) ** 2 - e**2)) / sqrt(np.pi)
                    )
                    if base == -1:
                        a, b = bank[key]["probes"][i]
                        assert (
                            abs(z[-1] - complex(2 * a / 1e9 - 1, 2 * b / 1e9 - 1))
                            < 2e-9
                        )
                assert abs(-cmath.phase(z[0] / z[1]) / (4 * q) - g) < 1e-12
    # Nonuniform gains on the three spokes need not have a common-background price.
    for values, expect in [((-1, -1, -1), -1), ((-2, 0, -1), -3)]:
        assert sum(values) == -3
        assert sum(2 * x + 1 for x in values) == -3
        assert 2 * values[0] + 1 == expect
