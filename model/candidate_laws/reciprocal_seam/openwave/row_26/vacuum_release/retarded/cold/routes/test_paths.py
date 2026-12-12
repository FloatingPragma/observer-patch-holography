"""Independent checks of paths, price references and the signed projection."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.electric import swap_term, CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.routes import (
    paths as h,
)


def test_same_endpoints_different_writes():
    for tag in (1, 5):
        for j in range(6):
            for k in (2, 4):
                direction = 1 if k == 2 else -1
                start = (j - 1) % 6
                end = (j + 1) % 6
                walk = [(start + direction * i) % 6 for i in range(k + 1)]
                # Transport the first address to the last contact,
                # compare the parity there and undo the transport.
                pairs = list(zip(walk, walk[1:]))
                for corner in (start, end):
                    word = [4] * 6
                    word[corner] = tag
                    flux = np.zeros(6)
                    for a, b in pairs + pairs[-2::-1]:
                        t = swap_term(word[a], word[b])
                        word[a], word[b] = t.left, t.right
                        flux[b if direction == 1 else a] += direction * t.flux
                    assert word.index(tag) == (end if corner == start else start)
                    signed = h.STEPS[k // 2 - 1, j] * (1 if corner == start else -1)
                    np.testing.assert_array_equal(flux, -CHARGE_THIRDS[tag] * signed)


def test_moments_and_kick():
    _, sites, table = h.comp.source()
    dipole = table @ sites @ h.g.B / 3
    np.testing.assert_allclose(dipole[0], -dipole[2], atol=1e-14)
    np.testing.assert_allclose(dipole[1], 0, atol=1e-14)
    for t in np.arange(11) * np.pi / 11:
        n = np.array([np.cos(t), np.sin(t)])
        x = h.MID @ n
        m = 0.5 - 0.75 * x**2
        v = h.CORNERS @ n
        np.testing.assert_allclose(h.STEPS @ x, np.tile(3 * v, (2, 1)), atol=1e-14)
        np.testing.assert_allclose(h.SHORT @ m, 5 / 8 - 9 * v * v / 4, atol=1e-14)
        for shift, expected in ((0, 1 / 32), (1 / 8, -3 / 32)):
            np.testing.assert_allclose(
                ((h.SHORT @ x) * (h.SHORT @ (m - shift))) @ h.CORNERS / 6,
                expected * n,
                atol=1e-15,
            )


def test_order_sum():
    a, b, x, y = np.random.default_rng(26).normal(size=(4, 27))
    ordered = (
        sum(
            np.exp(-r * s * (x - 1j * y) - 1j * (r * a + s * b))
            for r in (-1, 1)
            for s in (-1, 1)
        )
        / 4
    )
    real = -np.sin(y) * (
        np.sinh(x) * np.cos(a) * np.cos(b) + np.cosh(x) * np.sin(a) * np.sin(b)
    )
    np.testing.assert_allclose(ordered.imag, real, atol=1e-14)


def test_readings():
    obj = json.loads((h.HERE / "readings.json").read_text())
    assert len(obj["fine"]) == 12
    assert obj["fine"][1]["raw"]["apparent"] < 0
    for w, c in zip(obj["fine"], obj["coarse"], strict=True):
        for row in (w, w["raw"], w["launch_only"]):
            np.testing.assert_allclose(sum(row["landing"]), 0, atol=1e-17)
            np.testing.assert_allclose(
                -np.array(row["change"][0]) @ h.CORNERS / 12, row["reading"], atol=1e-17
            )
        assert abs(w["inferred"] - 1) < 0.00042
        assert abs(w["apparent"] - 1) < 0.0281
        assert abs(w["apparent"] - c["apparent"]) < 0.0011
        assert abs(w["kick_inward"] / w["expected"] + 3) < 0.0002
