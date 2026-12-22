"""Independent restrictions on the frozen readings, including the failed control."""

import base64
from fractions import Fraction
import json
from math import comb, log
import zlib

import numpy as np
import pytest
from scipy.linalg import expm

from ...unison_spindle import law as spindle
from ...unison_thread import reader
from .. import packet, prefix
from . import audit, carrier, matched, memory, predict, reserve, run, score
from .predict import HERE


def same(actual, expected):
    if isinstance(expected, dict):
        assert set(actual) == set(expected)
        for k, v in expected.items():
            same(actual[k], v)
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for x, y in zip(actual, expected, strict=True):
            same(x, y)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, abs=2e-10, rel=1e-10)
    else:
        assert actual == expected


def saved(name):
    return json.loads((HERE / name).read_text())


def test_controls_sealed_before_scoring():
    same(predict.forecast(), saved("predictions.json"))
    same(score.report(), saved("results.json"))
    same(audit.report(), saved("audit.json"))
    closed = saved("results.json")
    assert closed["durations"] == {"12": 480}
    assert closed["local_prefixes"] == dict(signal=1, quiet=1, clock=1)
    assert closed["gaps"] == dict(signal=47, quiet=-12)
    assert saved("audit.json")["pairs"]["quiet"]["fisher"] == pytest.approx(0.040956671)
    assert closed["paths"] == [
        dict(
            t=12,
            receiver=7,
            path=[18, 12, 11, 11, 10, 10, 13, 13, 19, 2, 6, 7],
            cancelled=[12, 7, 2, 17],
            like=False,
            n=480,
        )
    ]
    for row in closed["rows"].values():
        assert row["returns"] == row["correct"] == 96
    k, n = 55, 62
    p = sum(comb(n, j) * 0.495**j * 0.505 ** (n - j) for j in range(k, n + 1))
    assert closed["time_only"] == dict(k=k, n=n, p_upper=pytest.approx(p, abs=1e-19))
    assert p < 0.001 and min(closed["clock_log_ratios"].values()) > log(400)


def test_independent_projectors_and_covered_suffix():
    info, t, h = prefix.load()["zero"]
    port, link, cross = predict.inputs(info, t)
    basis = predict.ports.H
    reset = predict.field.RESET
    g = spindle.G
    a = spindle.RATIO
    # Polynomial spectral projections, no numerical choice of eigenbasis.
    identity = np.eye(5)
    z = (g - identity) @ (g - a * identity) / a
    q = g @ (g - identity) / (a * (a - 1))
    u = identity - z - q

    def pulse(k, x):
        return expm(1j * x * basis[port[k]])

    for name, (_, e, f, c, d) in predict.ROWS.items():
        p = saved("predictions.json")[name]
        v = (
            reset.conj()
            @ pulse(15, d * np.pi)
            @ pulse(11, c * np.pi)
            @ link
            @ pulse(9, cross)
        )
        for label, row in [
            ("minus", v),
            ("plus", v @ pulse(14, -f * np.pi) @ pulse(10, e * np.pi)),
        ]:
            sectors = np.array([abs(row @ proj @ reset) for proj in (z, u, q)])
            np.testing.assert_allclose(sectors, p[label]["radii"], atol=1e-12, rtol=0)
            if name == "signal0" and label == "minus":
                assert np.all(sectors < np.array([0.1933, 0.2409, 0.2691]))
            actual = abs(row @ expm(-1j * np.pi / 6 * g) @ reset) ** 2
            assert actual == pytest.approx(p[label]["native"], abs=1e-12)
    hidden = {k: v.copy() for k, v in t.items()}
    for k, x in hidden.items():
        if k == "lab":
            x[2:] = -1
        else:
            x[1:] = np.nan
    for k in ("lo", "hi"):
        hidden[k][2, 9] = t[k][2, 9]
    for x, y in zip(predict.inputs(info, hidden), (port, link, cross), strict=True):
        np.testing.assert_array_equal(x, y)


def test_observer_return_without_sign_and_actual_pulse_inputs():
    frozen = saved("predictions.json")
    _, original, _ = prefix.load()["zero"]
    # Source provenance check only. The receiver forecasts use no random key.
    seen = set()
    for row, j, key, info, t, h in run.load():
        if key not in seen:
            seen.add(key)
            w = np.frombuffer(
                zlib.decompress(base64.b64decode(info["records"])), dtype="u1"
            ).reshape(20, -1, 3)
            np.testing.assert_array_equal(w[12, 2], [12, 40, 40])
            np.testing.assert_array_equal(
                w[11, 2], [40, 40, 28] if h[1, 11] == 1 else [28, 10, 10]
            )
            for k in ("rate", "close"):
                np.testing.assert_array_equal(t[k], original[k])
            partial = {"lab": t["lab"][:4], "close": t["close"][:3]}
            assert score.forecast_return(info, partial) == h[2, 12]
            later = carrier.forecast(info, {k: t[k] for k in ("lo", "hi", "lab")})
            assert later["j"] == 7 and later["t"] == 12
        draws = np.random.default_rng(
            [1990003, 20261220, 73, list(predict.ROWS).index(row), j]
        ).random(2)
        first = draws[0] < frozen[row]["gate"]
        second = draws[1] < frozen[row]["plus" if first else "minus"]["native"]
        assert first == (h[1, 11] == 1) and second == (h[2, 12] == 1)
    assert len(seen) == 72
    assert score.decode_return(0, 0.5, [16, 12], True, True, True, True, False) is None
    assert score.decode_return(0, 0.2, [16, 12], True, True, True, True, True) is None


def test_matched_failure_and_no_pooling():
    result = matched.report()
    assert result == saved("matched_results.json")
    assert result["active"]["reply"][-1] == [5, 12, 19]
    assert result["active"]["thread"][-1] == [12, 19]
    for row in result["cross_law"].values():
        assert not row["same_draw_address"] and row["different_gains"] == [[2, 5]]
    for name in ("threadsignal", "threadquiet"):
        assert result["equal_after2"][name]
    panel = matched.load()
    for row in matched.SETTINGS:
        assert result["cases"]["reply" + row]["hand12"] == (
            1 if row == "signal0" else -1
        )
    a, b = [panel["replyquiet" + s] for s in ("0", "Pi")]
    for k in a[1]:
        np.testing.assert_array_equal(a[1][k][3:], b[1][k][3:])
    np.testing.assert_array_equal(a[2][2:], b[2][2:])


def test_minimum_and_held_predictions():
    prices = memory.report()
    assert prices == saved("memory.json")
    x = prices["bounds"]
    for k, s, op, bound in [
        ("-1", "upper", "<", 324),
        ("0", "lower", ">", 478),
        ("0", "upper", "<", 582),
        ("1", "lower", ">", 894),
    ]:
        val = Fraction(x[k][s]["exact"])
        assert val < Fraction(bound, 1000) if op == "<" else val > Fraction(bound, 1000)
    r = reserve.report()
    same(r, saved("reserve_results.json"))
    assert sum(bool(v.get("gain")) for v in r["cases"].values()) == 4
    for lab, expected in [("reply", [800, 0, 42]), ("thread", [920, 34, 0])]:
        assert [
            sum(v[lab][k] for v in r["cases"].values())
            for k in ("lists", "ternary_bad", "constant_bad")
        ] == expected
    first = next(arm for k, *arm in packet.load() if k == "1990003")
    assert memory.check(first, {-1: 0, 0: Fraction(1, 2), 1: 1}) == (220, 0)


def test_moving_carrier_separate_reader():
    # Different transport accounting, including the detector chosen by the words.
    for arm in prefix.load().values():
        i, t, _ = arm
        q = carrier.forecast(i, t)
        forecasts = reader.forecasts(i, t)
        origin = [f for f in forecasts if f["origin"] == 17]
        assert len(origin) == 1
        other = origin[0]
        assert (q["t"], q["j"], q["like"]) == (
            other["t"],
            other["j"],
            other["ambiguous"],
        )
        for k in ("p", "dephase"):
            assert q[k] == pytest.approx(other[k], abs=1e-10)
