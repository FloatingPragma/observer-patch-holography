"""Independent interval calculation on the two active alternatives at each visit."""

import json
from pathlib import Path

from mpmath import iv

from model.candidate_laws.reciprocal_seam_v4.openwave.calibration import detune
from model.candidate_laws.reciprocal_seam_v4.runner import check


def phase(t):
    return iv.mpc(iv.cos(t), -iv.sin(t))


def first(v, t):
    x, y, z = v
    return (x + 1j * y) / (1 + 1j), (y + 1j * x) / (1 + 1j), phase(2 * t) * z


def second(v, t):
    x, y, z = v
    g = iv.pi / 4
    w = iv.sqrt(g**2 + t**2)
    c, s = iv.cos(w), iv.sin(w) / w
    a = phase(g + t)
    hit = iv.mpc(0, g * s)
    return (
        x,
        a * (iv.mpc(c, t * s) * y + hit * z),
        a * (hit * y + iv.mpc(c, -t * s) * z),
    )


def sq(v):
    return v.real**2 + v.imag**2


def reading(v, t):
    x, y, z = v
    _, p, q = first(v, t)
    return 3 * sq(x - y) / 2 + sq(y - z) + sq(p - q)


def test_registered_sweep():
    data = detune.read()
    check(data, json.loads(Path(detune.__file__).with_suffix(".json").read_bytes()))
    for arm in ("detuned", "control"):
        t = iv.mpf(int(arm == "detuned")) / 27
        for name in ("registered", "undetuned"):
            probe = t if name == "registered" else iv.mpf(0)
            receipts = data[arm]["trials"]
            gaps = []
            for label, sign in (("plus", 1), ("minus", -1), ("sharp", 0)):
                if sign:
                    v = (iv.mpc(0.5), iv.mpc(0, -0.5), iv.mpc(sign) / iv.sqrt(2))
                else:
                    v = (iv.mpc(1), iv.mpc(0), iv.mpc(0))
                w = first(v, t)
                out = second(w, t)
                for stage, u in (("start", v), ("half", w), ("end", out)):
                    row = receipts[label][stage]
                    if stage != "half":
                        assert abs(row[name]["q"] - reading(u, probe)) < 1e-12
                        row = row["lower"]
                    for value, a in zip(row, u, strict=True):
                        assert abs(sq(a) - value) < 1e-12
                gaps.append(reading(out, probe) - reading(v, probe))
            contrast = gaps[0] - gaps[1]
            if arm == "control":
                assert all(0 in gap for gap in gaps)
            elif name == "registered":
                assert -0.058003 < contrast < -0.058002
                assert -0.100920 < gaps[2] < -0.100919
            else:
                assert -0.119551 < contrast < -0.119550


def test_one_contact():
    first_report, last_report = detune.single()
    assert 0.094 < first_report["q"] - last_report["q"] < 0.095
    assert abs(first_report["corrected"] - last_report["corrected"]) < 1e-13


def test_sharp_pendant():
    t = iv.mpf(1) / 27
    g = iv.pi / 4
    w = iv.sqrt(g**2 + t**2)
    r = phase(g + t) * iv.mpc(iv.cos(w), t * iv.sin(w) / w)
    drift = iv.mpf(1) / 4 + sq(r) / 2 + r.imag
    assert 0.00508419 < drift < 0.00508420
    initial, final = detune.pendant()
    assert abs(final["q"] - initial["q"] - drift) < 1e-12
    for row in (initial, final):
        assert abs(row["field"] - 5 / 108) < 1e-13
