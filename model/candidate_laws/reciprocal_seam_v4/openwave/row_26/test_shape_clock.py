"""Independent 90-word continuation without a reduced singlet basis."""

import json
import numpy as np
from . import shape_clock as c


def test_six_record_tangent():
    data = json.loads(c.OUT.read_bytes())
    assert data == c.report()
    rows = data["records"]
    assert [(r["volume"], r["axial"], r["face_area"]) for r in rows[:3]] == [
        ("0", "1", "-1"),
        ("3/8", "1", "-5/8"),
        ("15/32", "11/24", "1/96"),
    ]
    d = c.d
    words = d.t.pair.WORDS
    v = np.array([list(d.t.pair.initial(f)) for f in d.FACES], dtype=complex).T / 6
    delta = np.array([3, -1, -1, -1]) * float(d.STAR) * 1.5
    labels = np.eye(3)[np.array(words) - 1]
    z = (labels[:, :3] - labels[:, 5:2:-1]) / 2
    for r in rows:
        q = abs(v) ** 2 @ delta
        assert abs(q.sum()) < 1e-12
        b = -np.einsum("w,wic,wjc->ij", q, z, z) / (2 * float(d.STAR))
        np.testing.assert_allclose(
            b,
            [[float(c.R(t)) for t in row] for row in r["length_tensor"]],
            atol=1e-12,
            rtol=0,
        )
        for i in range(1 - r["count"] % 2, 5, 2):
            idx = np.arange(6)
            idx[i], idx[i + 1] = idx[i + 1], idx[i]
            perm = [words.index(tuple(w[j] for j in idx)) for w in words]
            v = ((1 - 1j) * v + (1 + 1j) * v[perm]) / 2


def test_dial_calibration():
    d = c.d
    g = float(d.STAR)
    for h, data in zip(
        d.HOLD, json.loads(d.OUT.read_bytes())["fixed"]["012"], strict=True
    ):
        h = float(h)
        strain = np.sqrt(
            np.linalg.eigvalsh(
                g
                * np.linalg.inv([[float(c.R(t)) for t in row] for row in data["gram"]])
            )
        )
        np.testing.assert_allclose(
            strain, sorted([h, h**-0.5, h**-0.5]), rtol=0, atol=2e-14
        )
        ratios = [
            np.sqrt(float(c.R(row["dual_area2"])) * 4 * g * g / 3)
            for row in data["faces"]
        ]
        np.testing.assert_allclose(
            ratios, [1 / h] + [np.sqrt((8 * h + h**-2) / 9)] * 3, rtol=0, atol=2e-14
        )
        assert abs(np.prod(strain) - 1) < 1e-13
