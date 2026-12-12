"""Direct checks using exit populations, both signs, and a separate matrix flight."""

import json
from fractions import Fraction as Q

import numpy as np
from mpmath import mp

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey import (
    read as r,
)


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())


def test_paths():
    p, _, _ = r.bridge.direction.prepare()
    C = r.bridge.paths.r.incidence(p)
    # All faces carrying these three first differences have known incidence.
    assert all(
        a >= 0 and b >= 0
        for a, b in zip(p["left"], p["right"], strict=True)
        if a in (0, 1, 2, 3) or b in (0, 1, 2, 3)
    )
    step = (
        np.eye(len(C), dtype=object)
        - (C * np.array([Q(2, 3 * k) for k in p["corners"]])) @ C.T
    )
    assert step[7, 6] == -Q(1, 9) and step[0, 7] == -Q(1, 171)
    assert (step @ C[:, 0])[7] == -Q(5, 171)
    assert C[:, 0] @ C[:, 0] == 6 and C[6, 0] == 0
    # Electrical means at t=1 precede the splitter. The t=2 change is
    # precisely the local order at 7. A step after that carries the reply.
    for rec in json.loads((r.HERE / "readings.json").read_bytes())["receivers"]:
        owner = rec["owner"]
        slots = {}
        for j, tap in enumerate(p["taps"]):
            if owner in tap[:4:3]:
                assert j != 7
                k = 0 if owner == tap[0] else 3
                slots[tap[k + 1]] = j, (1 if not k else -1)
        for name, y in (("direct", step @ C[:, 0]), ("reply", step[:, 7])):
            assert list(map(Q, rec[name])) == [
                slots[k][1] * y[slots[k][0]] for k in range(3)
            ]


def test_two_complex_exits():
    d = json.loads((r.HERE / "readings.json").read_bytes())
    with mp.workdps(55):
        V = mp.exp(-mp.mpf(6) / 5832)

        def fraction(x):
            q = Q(x)
            return mp.mpf(q.numerator) / int(q.denominator)

        def write(z, s, chi, scale=1, copy=False):
            E = z - s * mp.mpf(5) / 171
            phase = mp.exp(-1j * scale * ((E - 1) ** 2 - E**2) / 108)
            early = -1j * phase / 2
            late = 1j * mp.exp(1j * chi) / 2
            prob = abs(early) ** 2 + abs(late) ** 2
            if not copy:
                prob += 2 * V * (early * late.conjugate()).real
            assert 0 < prob < 1
            return mp.mpf("0.5") - prob

        for menu in d["menus"].values():
            for target in menu["directions"].values():
                x = target["weights"]

                def signal(chi, **kw):
                    change = 0
                    for weight, arm in zip(x, menu["arms"], strict=True):
                        z = fraction(arm["z"])
                        for sign in (-1, 1):
                            change += (
                                sign
                                * weight
                                * (
                                    write(z - mp.mpf(1) / 3, sign, chi, **kw)
                                    - write(z, sign, chi, **kw)
                                )
                                / 4
                            )
                    return change

                for key, shift in [("cos", 0), ("sin", mp.pi / 2)]:
                    chi = shift - mp.mpf(1) / 324
                    pred = target["derivatives"][key]["write"]
                    actual = signal(chi)
                    if pred == [0, 0]:
                        assert abs(actual) < 1e-45
                    else:
                        assert pred[0] < actual < pred[1]
                        assert abs(signal(chi, scale=2) - actual) > abs(actual) / 2
                    assert abs(actual + signal(chi + mp.pi)) < 1e-45
                    assert abs(signal(chi, copy=True)) < 1e-45
                if menu == d["menus"]["matched"]:
                    q = mp.mpf(5) / 11016
                    factor = V * mp.sin(-mp.mpf(5) / 9234) * mp.sin(mp.mpf(1) / 324) / 2
                    estimate = (
                        -mp.mpf(45)
                        / 2
                        * q
                        / mp.sin(q)
                        * signal(mp.pi / 2 - mp.mpf(1) / 324)
                        / factor
                    )
                    assert abs(estimate - fraction(target["work"])) < 1e-41


def test_pilot_reference():
    # A quadrature ratio on separately chosen + and - pilot copies.
    d = json.loads((r.HERE / "readings.json").read_bytes())
    for menu in d["menus"].values():
        for target in menu["directions"].values():
            for t in (-0.05, 0, 0.05):
                G = []
                for sign in (1, -1):
                    phase = 0j
                    for k, arm in zip(target["weights"], menu["arms"], strict=True):
                        for delta, prob in [
                            (0, 0.25 - k * t / 2),
                            (-1 / 3, 1 / 12 + k * t / 2),
                        ]:
                            E = float(Q(arm["z"])) + delta - sign * 5 / 171
                            phase += prob * np.exp(-1j * ((E - 1) ** 2 - E**2) / 108)
                    G.append(phase)
                assert abs(G[0]) > 0.999
                assert abs(np.angle(G[0] / G[1]) / 2 - float(r.PILOT)) < 1e-15
