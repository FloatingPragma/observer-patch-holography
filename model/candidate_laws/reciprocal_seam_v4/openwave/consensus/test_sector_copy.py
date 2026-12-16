"""Check the signed sums and the curl without using a diagonal transfer rule."""

import json
from itertools import product

import numpy as np
import pytest

from . import sector_copy as sc


def test_blank_and_oblique_smooth_test():
    for q in (4, 8, 16):
        x, y, z, wt, g = sc.sky(q)
        np.testing.assert_allclose((wt * (g**2)).sum(), 1)
        assert abs((wt * g).sum()) < 1e-14
        # A smooth plane-wave angular factor with nonconstant azimuth.
        for r in ([0, 4, 3], [1, -2, 0.5]):
            phase = r[0] * x + r[1] * y + r[2] * z
            cross = np.sum(wt * g * np.exp(1j * phase))
            assert abs(cross) <= np.pi * np.hypot(*r[1:]) / q**2


def direct(q, a, b):
    # Differentiate the spatial waves at m=1/2. Keep all mixed derivatives.
    x, y, z, wt, g = sc.sky(q)
    nu = np.stack(np.broadcast_arrays(x, y, z), axis=-1)
    lin, quad = sc.norms()
    step = 1 / 32

    def gradient(pos, first, read, s):
        w = -nu @ pos
        ell = np.zeros(3)
        for ctx, (u, v, coeff) in enumerate(((x, y, a), (y, x, b))):
            derivative = s * (-1) ** ctx * u / lin
            if ctx == first:
                derivative = u * z * w / quad
            weight = read * wt * sc.envelope(u, v) * (coeff[0] + coeff[1] * g)
            ell -= ((weight * derivative)[..., None] * nu).sum((0, 1))
        return ell / np.sqrt(2)

    ans = []
    for read in (1, g):
        total = 0
        for first, s, axis, side in product((0, 1), (-1, 1), (0, 1), (-1, 1)):
            grad = gradient(np.eye(3)[axis] * step * side, first, read, s)
            total += s * side * (-1) ** axis * grad[1 - axis] * grad[2] / (4 * step)
        ans.append(total)
    return ans


def test_independent_stress_difference():
    np.testing.assert_allclose(sc.norms(), sc.norms(96), rtol=2e-12)
    for q in (4, 8):
        data = sc.transfer(q, sc.screen.apparatus(4))
        for a, b in sc.DRIVES.values():
            np.testing.assert_allclose(
                sc.curls(data, a, b), direct(q, a, b), atol=2e-13
            )


def test_parking_rotation_and_gain_control():
    result = sc.parking()
    stored = json.loads(sc.OUT.read_text())["parking"]
    for key in result:
        if key != "patterns":
            np.testing.assert_allclose(result[key], stored[key], atol=2e-14, rtol=2e-12)
    # The sharp blank table fixes the unit. It was not used to launch the marks.
    norms = np.array(result["template_norms"])
    assert result["slot_weight"] == 1 / 16 and result["exposure"] == 1
    unit = np.sum(norms**2) / 32
    parked, moved = result["parked_and_moved"]
    rows = result["patterns"]
    for key, row in rows.items():
        for col, value in row.items():
            np.testing.assert_allclose(
                value, stored["patterns"][key][col], rtol=2e-12, atol=1e-14
            )
        angles = np.outer(row["pattern"], norms) / np.sqrt(32)
        p = np.mean(np.sin(angles) ** 2, axis=1)
        np.testing.assert_allclose(row["loss"], p, atol=1e-18, rtol=2e-13)
        assert abs(row["calibrated"] - p.sum() / unit) < 1e-12
        power = np.mean(np.square(row["pattern"]))
        assert 0 <= power - row["calibrated"] <= power * 0.01**2 / 3
        # Opposite detector errors and arbitrary different gains on the two sites.
        p0 = np.array([parked, 0.03])
        p1 = np.array([moved, 0.93])
        raw = p0 + (p1 - p0) * p
        for signs in product((-1, 1), repeat=6):
            a, b, c = result["rate_error"] * np.reshape(signs, (3, 2))
            est = sc.budget(raw + a, p0 + b, p1 + c, unit)
            assert abs(est - p.sum() / unit) <= result["budget_error"]
    np.testing.assert_allclose(rows["smooth"]["loss"], rows["alternating"]["loss"])
    assert 0.9999 < rows["extra"]["subtract_only"] < 1
    assert 1.9999 < rows["extra"]["calibrated"] < 2
    assert rows["opposite"]["loss"][0] == rows["extra"]["loss"][1] == 0
    with pytest.raises(ValueError):
        sc.budget([0, 0], parked, parked, unit)


def test_receipt():
    stored = json.loads(sc.OUT.read_text())
    result = sc.report()
    assert stored["arms"] == json.loads(json.dumps(sc.DRIVES))
    assert result["phase_erased"] < 1e-13
    assert abs(result["W1_imag"] + 0.5) < 1e-13
    np.testing.assert_allclose(
        result["denominators"], stored["denominators"], atol=1e-14
    )
    for row, ref in zip(result["trials"], stored["trials"], strict=True):
        assert row["q"] == ref["q"]
        assert row["sweeps_per_unit"] == ref["sweeps_per_unit"] == 5 * row["q"]
        np.testing.assert_allclose(row["smooth_drive"], ref["smooth_drive"], atol=2e-13)
        for key, answer in row["curl"].items():
            np.testing.assert_allclose(answer, ref["curl"][key], atol=2e-13)
    final = result["trials"][-1]
    assert np.max(np.abs(final["smooth_drive"][1])) < 1e-12
    np.testing.assert_allclose(final["curl"]["smooth"], [1, 0], atol=0.002)
    np.testing.assert_allclose(final["curl"]["both_alternating"], [0, 1], atol=0.002)
    np.testing.assert_allclose(final["curl"]["y_alternating"], [0, 0], atol=1e-12)
    np.testing.assert_allclose(final["curl"]["opposite_extras"], [1, -1], atol=0.002)
