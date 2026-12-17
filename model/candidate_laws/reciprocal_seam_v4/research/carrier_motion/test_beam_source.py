"""Reverse propagation, independent source forecasts and timing checks."""

import json
from functools import cache

import numpy as np
import pytest
from flint import arb, ctx
from scipy.special import ndtr

from . import beam_source as b
from .test_beam_tides import chart

DOC = json.loads(b.RAW.read_bytes())


@cache
def backward(scale):
    C, A, row, base, _ = chart()
    w, k = row("PW"), row("IK") + row("JK")
    launch = (w, k, k)
    observations = [(0, w), (1, w), (1, k), (2, w), (2, k), (3, w)]
    readings = []
    noise = []
    for n, x in observations:
        v = x.astype(float)
        flux = np.zeros(len(A))
        reply = np.zeros(3)
        back = np.zeros(6)
        for t in range(n - 1, -1, -1):
            step = 1 / A
            if t == 0:
                step[0] *= scale
            flux += step * (v @ C) / 3
            v -= C @ flux / 3
            reply[t] = 3 * (launch[t] @ C) @ flux
            for j, (s, q) in enumerate(observations):
                if s == t:
                    back[j] = -4.5 * (q @ C) @ flux
        readings.append(np.r_[base @ v - 2 * int(x is k), reply])
        noise.append(np.r_[3 * (v @ C), 3 * flux, back])
    return np.array(readings), np.array(noise) @ np.array(noise).T + 4 * np.eye(6)


def test_operators():
    for mode, factor in [("fixed", 1), ("faster", 1 + 2**-20), ("slower", 1 - 2**-20)]:
        m, v = backward(factor)
        assert np.max(abs(m - DOC["channels"][mode]["means"])) < 1e-12
        assert np.max(abs(v - DOC["channels"][mode]["covariance"])) < 1e-12
        assert abs(m[2, 4] - factor) < 1e-14
        assert max(abs(m[2, :4])) < 0.34 and 3.09 < np.sqrt(v[2, 2]) < 3.10
        assert max(abs(m[4, :4])) < 0.74 and m[4, 4] * 576 > 703
        assert v[4, 4] < 33 and v[5, 5] < 58
        assert max(abs(m[[1, 3, 5], 4])) < 2.5
        assert m[5, 6] == 1 and m[3, 5] == 1
    C, A, row, _, _ = chart()
    w, k = row("PW"), row("IK") + row("JK")
    assert (k @ C) @ (k @ C) == 2

    def M(x):
        return C @ ((x @ C) / A) / 9

    for m in (row("HG"), row("VH")):
        assert w @ m == k @ m == w @ M(m) == 0
        assert abs(k @ M(m) - 1 / 9) < 1e-15
        assert abs(w @ M(M(m))) <= 1 / 162 + 1e-15


def test_bounds():
    with ctx.workprec(144):

        def tail(gap, var):
            return (gap / (2 * arb(var)).sqrt()).erfc() / 2

        assert 10 * tail(1000, 58) < arb("1e-30")
        k = (arb(1) / (9 * 60) + tail(125 - 60, 33).sqrt()) ** 2
        p = (arb(1) / (162 * 1000) + tail(1400 - 1000, 58).sqrt()) ** 2
        assert k + p < arb(".00000344")
        low = (-(arb(".342") ** 2) / (2 * arb("3.09") ** 2)).exp() / (
            (2 * arb.pi()).sqrt() * arb("3.10")
        )
        high = 1 / ((2 * arb.pi()).sqrt() * arb("3.09"))
        assert low > arb(".127") and high < arb(".130")
        assert 256 * (-2 * 2**48 * (arb("2.5e-7") - arb("1e-12")) ** 2).exp() < arb(
            "1.35e-13"
        )


def test_all_settings():
    ans = b.make()
    assert ans == json.loads((b.HERE / "beam_source.json").read_bytes())
    old = json.loads(b.source.FILES[0].read_bytes())
    independent = b.source.measure(old["receivers"]["C"])[0]
    for j, (name, trial) in enumerate(ans["stages"].items()):
        for setting, arm in trial["settings"].items():
            actual = DOC["trials"][name][setting]
            control = setting in ("faster", "slower", "threshold")
            p = independent["blank" if control else setting][6 + j]
            m, v = backward(
                {"faster": 1 + 2**-20, "slower": 1 - 2**-20}.get(setting, 1)
            )
            threshold = 576 * (1 - 2**-20 if setting == "threshold" else 1)
            for n, sign in enumerate((1, -1)):
                for rate, u in [
                    (arm["K_correct_by_first"][n], m[2, 4]),
                    (actual["local_K"][n] / DOC["attempts"], 1),
                ]:
                    expected = p @ ndtr(
                        (576 * u + sign * m[2, :4] - threshold) / np.sqrt(v[2, 2])
                    )
                    assert abs(expected - rate) < b.EPS + 6e-8
                v1 = arm["K1_K2_P2_P3_checks"][n]
                assert v1["1"] == v1["4"] and v1["2"] == v1["8"]
                assert v1["1"] + v1["2"] == DOC["joint_checks"]
            lo, hi = arm["effective_gain_minus_one"]
            u = {"faster": 2**-20, "slower": -(2**-20)}.get(setting, 0)
            assert lo < u < hi
            if u == 0:
                assert max(abs(lo), abs(hi)) < 8.1e-9
            if setting == "threshold":
                assert arm["remote_threshold_residual"][0] > 9e-7
        for key, result in trial["differences"].items():
            x, y = result["P_change_from_new_K_hits"]
            resolved = key == "exchange+" or (j == 1 and key != "BFA_only+")
            assert (min(abs(x), abs(y)) > 5e-7) == resolved
            for forecast in result["P_change_on_positive_from_earlier_source"].values():
                assert max(abs(x - forecast), abs(y + forecast)) < 6.04e-7


def test_uneven_clock_and_calibration():
    cal = b.calibrations(DOC)["P"]
    marks = DOC["trials"]["VH"]["blank"]["P_marks"]
    with pytest.raises(ValueError):
        b.mark_check([marks[0], marks[2], marks[3]], cal)
    with pytest.raises(ValueError):
        b.invert(0.1)
