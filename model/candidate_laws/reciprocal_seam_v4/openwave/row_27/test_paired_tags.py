"""Test detector norm, all-separation bound and a native chart readout."""

from fractions import Fraction as F
import json

import numpy as np

from . import paired_tags as t


def test_replay():
    data = json.loads(t.OUT.read_bytes())
    assert t.read() == data
    for row in data["readings"].values():
        p = np.array(row["joint_plus"]) / data["unit"]
        assert np.min(p[:, :, 1] - p[:, :, 0]) > 0.000104
        assert row["averaged_disturbance_frobenius"] / data["unit"] < 0.00308
        for key in ("first_plus", "second_plus", "delayed_second_plus"):
            plus, minus = row[key]
            assert (minus - plus) / data["unit"] > 0.00021


def test_cauchy_bound():
    prior = json.loads(t.w.c.lag_reserve.OUT.read_bytes())
    d = json.loads(t.w.pc.b.OUT.read_bytes())["d"]
    for weights in (prior["reference"], prior["through_lag"][2]["rival"]):
        purity = sum(
            F(x, prior["scale"]) ** 2 / m for x, m in zip(weights, d, strict=True)
        )
        assert purity < F("0.00607")
    assert F("1.732") ** 2 < 3
    assert F(".13401") ** 2 * (F(".00607") - F(1, 243)) < F(".00593") ** 2
    assert 27 < F("5.197") ** 2 and F(".00399998") < F(1000, 250001)
    for error, margin in ((".00308", ".000154"), (".00593", ".000095")):
        assert (F(".0547") - F(error) * F("5.197")) * F(".00399998") > F(margin)
    assert F(4 * t.D * t.D, (t.D - 1) ** 2) < F("4.01")


def test_native_port_and_mixed_control():
    # Complex transported ray instead of first colour.
    eye = np.eye(3)
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    layer = (np.eye(9) + 1j * swap) / np.sqrt(2)
    p = t.port_pulse.rays()[0]
    detector = np.kron(np.outer(p, p.conj()), eye)
    hit = []
    for sign in t.SIGNS:
        op = np.kron(eye, t.port_pulse.exposure(sign * t.port_pulse.ANG))
        assert np.max(abs(op.conj().T @ detector @ op - detector)) < 1e-14
        u = layer @ op
        hit.append(u.conj().T @ detector @ u)
    difference = hit[0] - hit[1]
    assert abs(np.linalg.norm(difference) - 1) < 1e-14
    assert abs(np.trace(difference)) < 1e-14
    _, cases = t.w.pc.samples()
    for x in (cases["A"], cases["B"]):
        pair = t.w.pc.b.sr.o.region(x, 0, 2)
        assert abs((difference @ pair).trace().real + 0.054728644) < 1e-8


def test_short_carry_by_direct_visits():
    _, (a, b) = t.w.pc.b.sr.inputs()
    cases = t.w.pc.samples()[1]
    x = cases["A"]
    expected = t.pair(x, a, b, 8)[2]
    y = sum(t.send(x, s, a) for s in t.SIGNS) / 2
    y = (y + t.EPS**2 * t.Z[:, None] * y * t.Z) / (1 + t.EPS**2)
    for u in [b, a, b, a, b, a, b]:
        y = u @ y @ u.conj().T
    got = [t.plus(t.send(y, s, a)) for s in t.SIGNS]
    np.testing.assert_allclose(got, expected, rtol=0, atol=1e-12)
