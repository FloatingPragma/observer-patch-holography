"""Independent two-word formulas with simultaneous calibration and readout errors."""

import json

from mpmath.ctx_iv import MPIntervalContext

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import offset

iv = MPIntervalContext()
iv.dps = 45
eps = iv.mpf(["-0.0001", "0.0001"])


def exact(name, j, rival=False):
    f = j - int(name == "shifted")
    d = iv.mpf(6 * f + 9) / 108
    if name == "bias":
        d -= iv.mpf(1) / 18
    if rival:
        d += iv.mpf(max(0, abs(f + 3) - 3) ** 2 - max(0, abs(f) - 3) ** 2) / 18
    g = iv.pi / 4
    w = iv.sqrt(g**2 + (d / 2) ** 2)
    assert w < iv.pi / 2
    p = (g * iv.sin(w) / w) ** 2
    return p, 0.5 + (-1 if name == "phase" else 1) * p * d / (2 * g)


def test_replay():
    saved = json.loads((offset.det.HERE / "offset.json").read_bytes())
    offset.det.check(offset.read(), saved)
    assert set(saved["cases"]) == {"registered", "shifted", "bias", "phase"}
    for name, row in saved["cases"].items():
        for j, pair in zip(
            (-1, 0, 1, 1), [*row["calibration"], row["held"], row["rival"]], strict=True
        ):
            p, q = exact(name, j, pair is row["rival"])
            assert abs(pair["p"] - p) < 1e-14
            assert abs(pair["q"] - q) < 1e-14


def test_intervals():
    for name in ("registered", "shifted", "bias", "phase"):
        p1, q1 = exact(name, -1)
        p0, q0 = exact(name, 0)
        ratio = (q0 + eps - 0.5) / (p0 + eps)
        next_ratio = 2 * ratio - (q1 + eps - 0.5) / (p1 + eps)
        u = iv.sqrt(1 + ratio**2)
        z = u * iv.sqrt(p0 + eps)
        assert z > 0 and z < 1
        g = iv.atan2(z, iv.sqrt(1 - z**2)) / u
        assert iv.pi / 4 in g
        v = iv.sqrt(1 + next_ratio**2)
        pred = (iv.sin(g * v) / v) ** 2
        coherent = 0.5 + next_ratio * pred
        p, q = exact(name, 1)
        assert abs(pred - p) < 0.00025
        assert abs(coherent - q) < 0.0005
        _, rival = exact(name, 1, True)
        if name == "shifted":
            assert abs(coherent - rival - eps) < 0.0006
        else:
            assert abs(coherent - rival - eps) > 0.016
