"""Check the exterior launch, unobserved paths, and one-stop recovered modes."""

import json

from flint import arb, arb_mat, ctx
import numpy as np
import sympy as sp

from ..row_26 import probe_paths as paths
from . import incident_return as r
from . import one_sign


def test_frozen_subtraction_and_other_ports():
    weight, lap, s, readers, seams, _ = r.light.chart()
    assert seams * sp.Matrix(r.j.FLUX) == 0 * s
    # Carry the whole first kick through the hold. Only the extra kick due to
    # terminal charge transfer remains after subtracting a no-release copy.
    for key, shift in r.ports().items():
        for sigma in (-1, 1):
            p = 3 * sigma * readers[key]
            q = weight * p
            assert seams.T * q == sigma * sp.Matrix(shift)
            blank = q + weight * (p - lap * q / 3)
            for t in (-1, 0, 1):
                live = q + weight * (p - (lap * q + 4 * t * s) / 3)
                assert (readers["P0"].T * (live - blank))[0] == sp.Rational(-4 * t, 9)


def test_replay_delay_and_held_controls():
    saved = json.loads(r.OUT.read_bytes())
    now = json.loads(json.dumps(r.report()))
    for key in saved:
        if key in ("manifest_sha256", "incident", "marks", "columns", "scale"):
            assert saved[key] == now[key]
        elif key == "T_and_positive_by_sign":
            for s in ("1", "-1"):
                np.testing.assert_allclose(now[key][s], saved[key][s], atol=1, rtol=0)
        else:
            err = 2e-12 if key == "late_fraction" else 1
            np.testing.assert_allclose(now[key], saved[key], atol=err, rtol=0)
    k = r.response()
    assert abs(k[:8, 1:]).max() < 1e-14
    assert abs(k[5, 0] - 2 * k[4, 0]) < 1e-14
    assert k[8, 1] < 0 < r.response(True)[8, 1]
    assert abs(r.response(True)[8:10, 1:5] @ r.j.nulls()).max() < 1e-14
    assert abs(k[8, 1:5] @ r.j.nulls()[:, 0]) > 2.5e-5
    lo, hi = r.arms(k)
    assert min(lo[8] + lo[9], hi[8] + hi[9]) > 0.02589
    assert now["late_fraction"][1] - now["late_fraction"][0] > 7.7e-5
    assert 2 * 8e-7 / (0.02589 - 2 * 8e-7) < 7.7e-5


def test_path_intervals_and_stop_eight_rank(monkeypatch):
    original = paths.field
    saved = json.loads(r.OUT.read_bytes())["T_and_positive_by_sign"]
    base = json.loads(r.j.OUT.read_bytes())["joint"]
    rows = []
    late = {}
    with ctx.workprec(144):
        rates = paths.parameters()
        _, _, _, gain = one_sign.coefficients()

        def common(sign):
            a, u = one_sign.turn(-1 - sign)
            _, v = one_sign.turn(-1 + sign)
            return abs(a * u * v) ** 2

        for sigma in (1, -1, 0):

            def field(word, link, sign=sigma):
                return original(word, link) + sign * ((link == "GH") - (link == "GI"))

            monkeypatch.setattr(paths, "field", field)
            for mark, state in enumerate(paths.walks(), 1):
                if mark < 8 or (mark == 9 and not sigma):
                    continue
                data = dict(paths.predictions(state, rates))
                mean = [
                    sum(
                        values[i + 5] * (("H" in mask) - ("I" in mask))
                        for mask, values in data.items()
                    )
                    for i in range(5)
                ]
                pos = [
                    sum(
                        values[i + 5]
                        for mask, values in data.items()
                        if "I" in mask and "H" not in mask
                    )
                    for i in range(5)
                ]
                if sigma:
                    record = saved[str(sigma)][mark - 6]
                    for vals, integer in zip((mean, pos), record, strict=True):
                        assert all(
                            abs(v * r.SCALE - q) < 1
                            for v, q in zip(vals, integer[:5], strict=True)
                        )
                if mark == 9:
                    late[sigma] = mean
                if mark == 8:
                    rows.append(mean[1:])
                    for v, f in zip(pos[1:], rates[1], strict=True):
                        slope = (
                            gain
                            * common(sigma)
                            / common(0)
                            * int(f.numerator)
                            / int(f.denominator)
                        )
                        assert (v - slope).contains(0)
                    if not sigma:
                        for key, vals in (("T8", mean), ("positive_P0_at_8", pos)):
                            assert all(
                                abs(v - q) < 1e-12
                                for v, q in zip(vals, base[key][1:6], strict=True)
                            )
                        rows.append(pos[1:])
        # Direct inverse of the enclosed matrix gives a per-entry noise bound.

        inv = arb_mat(rows).inv()
        assert max(sum(abs(inv[i, j]) for j in range(4)) for i in range(4)) < 63000

        # Predict the ninth contrast and the independent G switch on a held input.
        x = arb_mat([[1], [-2], [3], [-4]]) / 160
        target = arb_mat(
            [
                [
                    (a - b) * 2 / 9
                    for a, b in zip(late[-1][1:], late[1][1:], strict=True)
                ],
                [arb(a.numerator) / a.denominator for a in rates[0]],
            ]
        )
        forecast = target * inv
        assert sum(abs(forecast[0, j]) for j in range(4)) < 5.05
        assert sum(abs(forecast[1, j]) for j in range(4)) < 1664
        result = forecast * (arb_mat(rows) * x)
        for i in (0, 1):
            assert (result[i, 0] - (target * x)[i, 0]).contains(0)
        assert arb(".00000609439") < result[0, 0] < arb(".00000609440")
        assert arb(".0004002710") < result[1, 0] < arb(".0004002711")
