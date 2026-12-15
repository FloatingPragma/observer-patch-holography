"""Exact shape extraction, independent qutrit readout and instrument controls."""

from fractions import Fraction as F
import json

import numpy as np

from . import impulse_cycle as c


def test_held_and_affine_inputs():
    data = c.report()
    assert json.loads(c.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    for name, source in c.sources().items():
        row = data["panels"][name]
        raw = row["taps"]
        assert all(min(values) > F(1, 100) for values in raw.values())
        for link, values in raw.items():
            assert c.taps(source, link, len(values), classical=True) == c.taps(
                c.sources()["blank"], link, len(values), classical=True
            )
        live = c.h.measure(source)
        fresh = c.h.measure(source, True)
        x = 12 * (live["active_odd"] - c.h.J)
        y = -192 * (live["match"] - fresh["match"])
        ans = row["inferred"]
        assert ans["x"] == x and ans["y"] == y and ans["first"] == 0
        assert ans["predict_live"] == live["match"]
        assert ans["predict_reset"] == fresh["match"]
        assert ans["predict_CDE"] == row["observed_CDE"] == (3 * x + 2 * y) / 128
        delta = (3 * x + 2 * y) / 128
        dg = source
        for edge in ("DG", "GH", "GI"):
            dg = c.e.gate(dg, edge)
        assert c.h.sign(dg, "DG") == c.h.J + (3 * x + 2 * y) / 48
        assert raw["CD"] == [
            F(1, 4),
            F(1, 8),
            (F(1, 4) - delta) / 4,
            (F(1, 4) - delta) / 4,
        ]
        assert raw["ED"] == [F(1, 2), (F(1, 2) - delta) / 2]
        assert raw["ID"] == [(64 + 3 * x) / 256] * 3 + [(128 - 3 * x) / 1024]
        for edge in ("DI", "IC", "DC", "CI", "DE", "EC", "CE"):
            assert len(set(raw[edge])) == 1


def test_resolution():
    error = F(1, 100000)
    a2 = 12 * (2 * error + error**2 / 2)
    a3 = 12 * (4 * error + 2 * error**2 + error**3 / 3)
    b = a3 + a2 / 2
    assert a2 < F(".000241") and a3 < F(".000481") and b < F(".000602")
    assert 2304 / (9 - 12 * (F(9, 268) + b)) ** 2 < 32
    x = 32 * b
    y = 64 * a2 + 3 * x / 2
    assert x < F(".020") and y < F(".046") and (x + y) / 192 < F(".00035")


def test_arbitrary_station_filters():
    def convolution(x, y):
        return [sum(x[j] * y[k - j] for j in range(k + 1)) for k in range(len(x))]

    def filtered(data, t):
        out = {}
        for i, (edge, tag) in enumerate(data.items(), start=1):
            a, b = map(ord, edge)
            series = [(i + t) * q for q in tag]
            # Drive-dependent station tails, fixed directed tail, reciprocal
            # drive-dependent tail. First delays have already been stripped.
            for h in (a * t, b * t * t, i, a * b * t):
                series = convolution(series, [F(1), F(h, 40), F(-h, 70), F(h, 200)])
            out[edge] = series
        return out

    blank = c.measure(c.sources()["blank"])
    high = c.measure(c.sources()["high"])
    other = c.measure(c.sources()["hidden_low"])
    sample = {
        k: [(2 * a + b) / 3 for a, b in zip(high[k], other[k], strict=True)]
        for k in high
    }
    new, base = filtered(sample, 3), filtered(blank, 1)
    y = c.infer(new, base)
    assert y == c.infer(sample, blank)
    assert (y["x"], y["y"]) == (F(2, 3), F(-1, 3))
    assert c.shift(new, base, "CDE", 1) == (y["predict_CDE"],)
    # A changing one-direction tail falls outside the calibration.
    new["ED"][1] += new["ED"][0] / 10
    assert c.shift(new, base, "CDE", 1) == (y["predict_CDE"] - F(1, 10),)


def test_two_unmarked_pilots():
    # D,G,H,I. Forget H and I only after the third contact. No permutation
    # expansion or detector tag contraction from the main calculation.
    mix = np.eye(3) / 3
    ray = np.diag([1.0, 0.0, 0.0])

    def turn(state, i, j):
        a = state.reshape([3] * 8)
        b = a + 1j * a.swapaxes(i, j)
        return ((b - 1j * b.swapaxes(i + 4, j + 4)) / 2).reshape(81, 81)

    def lottery(i, j, p):
        eye = np.eye(81)
        swap = eye.reshape([3] * 8).swapaxes(i, j).reshape(81, 81)
        return ((1 + p) * eye + (1 - 3 * p) * swap) / 108

    for i, p in enumerate((1 / 6, 1 / 2)):
        hidden = (5 + 6 * i) / 24
        arms = [
            lottery(1, 2, p),
            (2 * lottery(1, 3, hidden) + lottery(2, 3, 2 / 3 - hidden)) / 3,
        ]
        for rho, d in zip(arms, (3, 2), strict=True):
            for edge in ((0, 1), (1, 2), (1, 3)):
                rho = turn(rho, *edge)
            dg = rho.reshape(9, 9, 9, 9).trace(axis1=1, axis2=3)
            delta = d * (2 * i - 1) / 128
            for sender in ("C", "E"):
                # D,G,C,E immediately before CD4. BC has halved C's tag.
                mark = (
                    np.kron((ray - mix) / 2, mix)
                    if sender == "C"
                    else np.kron(mix, ray - mix)
                )
                trial = np.kron(dg, mark)
                values = []
                for edge in ((0, 2), (0, 3), (0, 1)):
                    trial = turn(trial, *edge)
                    values.append(1.5 * trial[:27, :27].trace().real)
                want = (
                    [0.25, 0.125, (0.25 - delta) / 4]
                    if sender == "C"
                    else [0, 0.5, (0.5 - delta) / 2]
                )
                np.testing.assert_allclose(values, want, rtol=0, atol=1e-14)
