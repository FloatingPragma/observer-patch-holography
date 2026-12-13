"""Independent enclosures of the waiting phase and probability resolution."""

import json
from mpmath.ctx_iv import MPIntervalContext
from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import calibrate as ca

iv = MPIntervalContext()
iv.dps = 40


def near(y, eps):
    return iv.mpf(y) + iv.mpf([-eps, eps])


def instrument(field, trial, eps):
    g = iv.pi / 4
    d = iv.mpf(field * 6 + 9) / 216
    r = iv.sqrt(g * g + d * d)
    exact = (g * iv.sin(r) / r) ** 2
    assert abs(exact - trial["transfer"]) < 1e-14
    assert abs(0.5 - d / g * exact - trial["odd"]) < 1e-14
    p = near(trial["transfer"], eps)
    o = near(trial["odd"], eps)
    q = (1 - 2 * o) / (2 * p)
    sin_sq = p * (1 + q * q)
    c = iv.sqrt(1 - sin_sq)
    ghat = iv.atan2(iv.sqrt(sin_sq), c) / iv.sqrt(1 + q * q)
    dhat = q * ghat
    assert g in ghat and d in dhat
    # Drop the per-visit common exchange phase.
    phase = iv.mpc(iv.cos(dhat), -iv.sin(dhat))
    return (
        phase * iv.mpc(c, q * iv.sqrt(p)),
        phase * iv.mpc(0, iv.sqrt(p)),
        phase * iv.mpc(c, -q * iv.sqrt(p)),
        2 * dhat,
        ghat,
    )


def inverse(y):
    assert abs(y) < 1
    return iv.atan2(iv.sqrt(1 - y * y), y)


def arg(z):
    return iv.atan2(z.imag, z.real)


def conj(z):
    return iv.mpc(z.real, -z.imag)


def test_interval():
    saved = json.loads((ca.HERE / "calibrate.json").read_bytes())
    for trial in saved["experiments"].values():
        for eps in (1e-14, 1e-7):
            a, b, c, d, _ = instrument(trial["reference_AB"], trial["active_AB"], eps)
            h, _, _, _, g = instrument(trial["write_AH"], trial["active_AH"], eps)
            x = a * h
            y = b * iv.cos(g)
            z = b * iv.mpc(0, iv.sin(g))
            r = conj(x) * y
            t = conj(x * b) * y * c
            base = abs(x * b) ** 2 + abs(y * c) ** 2 + abs(z * c) ** 2
            assert d > 0
            assert arg(r) - 2 * d > 0 and arg(r) < iv.pi / 2
            assert arg(t) < 0 and arg(t) - 2 * d > -iv.pi / 2
            det = r.imag * t.real - r.real * t.imag
            assert det > 0.031
            for label in ("active_only", "registered", "marked"):
                a = 0.5 - near(trial[label]["odd2"], eps)
                b = (near(trial[label]["lower3"], eps) - base) / 2
                re = (b * r.imag - a * t.imag) / det
                im = (b * r.real - a * t.real) / det
                ideal = (
                    (0, 0)
                    if label == "marked"
                    else ((1, 0) if label == "active_only" else (iv.cos(d), -iv.sin(d)))
                )
                if eps == 1e-14:
                    exact = iv.mpc(*ideal)
                    assert abs(0.5 - (r * exact).real - trial[label]["odd2"]) < 1e-12
                    assert (
                        abs(base + 2 * (t * exact).real - trial[label]["lower3"])
                        < 1e-12
                    )
                assert abs(re - ideal[0]) < 0.0001 and abs(im - ideal[1]) < 0.0001
            for count, label in ((0, "active_only"), (1, "registered")):
                o = near(trial[label]["odd2"], eps)
                p = near(trial[label]["lower3"], eps)
                result = (arg(r) - inverse((0.5 - o) / abs(r))) / d
                charge = (arg(t) + inverse((p - base) / (2 * abs(t)))) / d
                assert count in result and count in charge
                assert abs(count - result) < 0.001
                assert abs(count - charge) < 0.05
        assert trial["active_only"]["odd2"] - trial["registered"]["odd2"] > 0.0069
        assert trial["active_only"]["lower3"] - trial["registered"]["lower3"] > 0.00026
