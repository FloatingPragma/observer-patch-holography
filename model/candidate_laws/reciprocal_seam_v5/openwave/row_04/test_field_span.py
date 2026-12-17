"""Check World displacements, sector accounting and signed transfer intervals."""

import json
from pathlib import Path

import numpy as np
from mpmath.ctx_iv import MPIntervalContext

from . import field_span as s


def test_star():
    data = json.loads(Path(s.__file__).with_suffix(".json").read_text())
    assert data["manifest"] == s.frames.stream.PIN
    assert data["contacts"] == s.registration()
    assert tuple(data["homes"]) == s.NAMES
    assert data["launch"] == [0.25] * 4
    np.testing.assert_allclose(data["copied"], 0.25, atol=1e-14, rtol=0)
    for w, f, _ in s.prepare(s.PHASES[0]):
        sector = s.law.Sector(s.EDGES, dict(enumerate(w)), f)
        assert [sector.exterior[i] for i in s.SEATS] == [0, -1, -1, -1]
        assert sector.layers == ((0,), (1,), (2,))
    _, views = s.frames.frames()
    assert len(views) == 28
    for chart, _, points in views:
        xyz = np.array([points[name] for name in s.NAMES])
        # Compare integer coordinates exactly, checking all seven translations.
        b = chart % 2
        assert (xyz[1:] - xyz[0]).tolist() == [[0, -b, -2], [-2, -b, 0], [0, -2 - b, 0]]
        # Within the four active sites all positions differ, but a larger view
        # on the original axes has ambiguities even among the 41 known homes.
        counts = [list(points.values()).count(points[n]) for n in s.NAMES]
        assert counts == ([1, 2, 3, 2] if not b else [1] * 4)


def test_first_movements():
    data = json.loads(Path(s.__file__).with_suffix(".json").read_text())
    iv = MPIntervalContext()
    iv.dps = 35
    g, d = iv.pi / 4, iv.mpf(1) / 72
    w = iv.sqrt(g * g + d * d)
    phase = iv.exp(-1j * (g + d))
    a = phase * (iv.cos(w) + 1j * d * iv.sin(w) / w)
    b = phase * 1j * g * iv.sin(w) / w
    c = phase * (iv.cos(w) - 1j * d * iv.sin(w) / w)
    h = abs(b) ** 2
    assert h * (1 - h) ** 2 > 0.124
    sharp = [(1 - h) ** 3, h, h * (1 - h), h * (1 - h) ** 2]
    for x, y, z in zip(sharp, data["sharp"], s.readings(None), strict=True):
        assert abs(x - y) < 1e-13 and abs(x - float(z)) < 1e-13

    contrasts = []
    for j, (phases, row) in enumerate(zip(s.PHASES, data["comparisons"], strict=True)):
        assert list(phases) == row["pi_over_8"]
        for sign, key in ((1, "plus"), (-1, "minus")):
            angles = np.array(phases) * sign
            np.testing.assert_allclose(
                s.readings(angles, copied=True), 0.25, atol=1e-14, rtol=0
            )
            home = iv.mpf(1) / 2
            for k, angle in enumerate(angles):
                arriving = iv.exp(1j * (int(angle) * iv.pi / 8 - 2 * d * k)) / 2
                home, leaf = a * home + b * arriving, b * home + c * arriving
                p = abs(leaf) ** 2
                if k == j or j == 3:
                    assert sign * (p - 0.25) > (0.249 if k == j else 0.041)
                assert abs(p - row[key][k + 1]) < 1e-13
                # Exactly one incident activation. Earlier visits cannot change
                # this leaf and subsequent visits preserve its answer.
                assert abs(s.readings(angles, k)[k + 1] - 0.25) < 1e-13
                assert abs(p - float(s.readings(angles, k + 1)[k + 1])) < 1e-13
            assert abs(abs(home) ** 2 - row[key][0]) < 1e-13
            np.testing.assert_allclose(s.readings(angles), row[key], atol=1e-13, rtol=0)
        contrasts.append(np.subtract(row["plus"][1:], row["minus"][1:]) / 2)
    r = np.array(contrasts[:3])
    assert np.max(abs(np.tril(r, -1))) < 1e-13
    assert np.linalg.svd(r, compute_uv=False)[-1] > 0.101
