"""Check each optical path and recombine the common-flash offers independently."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
DATA = json.loads((HERE / "readings.json").read_bytes())


def test_identity_and_weights():
    for k, h in DATA["inputs"].items():
        assert h == sha256((HERE.parent / f"{k}.json").read_bytes()).hexdigest()
    flash = json.loads((HERE.parent / "listen.json").read_bytes())
    for i, bank in enumerate(DATA["banks"]):
        p = (16 * Q(bank["work"]) - 27) / 245
        a = (1 - p) * Q(31, 287)
        assert list(map(Q, bank["weights"])) == [1 - p - 2 * a, p, a, a]
        for panel in flash["panels"]:
            r, _ = map(Q, panel["predictions"][i]["vacancy"])
            assert p == 31 * r / (287 + 31 * r)
            for row in panel["rows"]:
                for k in range(2):
                    heard = all(
                        max(
                            abs(t[k][j])
                            for t in observer["ticks"]
                            for j in range(len(t[k]))
                        )
                        > flash["threshold"]
                        for observer in row["answers"]
                    )
                    assert heard == (sum(row["mask"]) < 2)


def test_fermat_and_transmission():
    for panel in DATA["panels"]:
        alpha = panel["angle"]
        N = panel["side"] ** 2
        for axis, row in zip((None, 0, 60, -60), panel["paths"], strict=True):
            left, right = row["heights"]
            assert 0 < min(left, right) <= max(left, right) < 1
            path = np.array([[-2, 0.5], [left - 1, left], [1 - right, right], [2, 0.5]])
            seg = np.diff(path, axis=0)
            D = np.eye(2)
            if axis is not None:
                x = np.deg2rad(axis - alpha)
                u = np.array([np.cos(x), np.sin(x)])
                D += 2 * np.outer(u, u) / (N - 1)
            # Invert the speed tensor, independent of the minimizer's metric formula.
            w = seg.copy()
            w[1] = np.linalg.solve(D, seg[1])
            time = np.sqrt((w * seg).sum(axis=1))
            p, q, r = w / time[:, None]
            # Convex supporting-plane bounds at the two contacts certify the minimum.
            corners = np.array([[0, 1], [1, 0], [0, -1], [-1, 0]])
            assert min((corners - path[1]) @ (p - q)) > -1e-12
            assert min((corners - path[2]) @ (q - r)) > -1e-12
            assert abs(2 * np.sqrt(6) * (time.sum() - 4) - row["return_change"]) < 1e-12
            assert row["return_change"] < 1e-12 and row["turn"] > -1e-12
            np.testing.assert_allclose(
                row["held_velocity"],
                seg / time[:, None] / np.sqrt(6),
                rtol=0,
                atol=1e-8,
            )
            angles = np.arctan2(seg[:, 1], seg[:, 0])
            assert abs(angles[-1] - angles[0] - row["turn"]) < 1e-12
            assert abs(np.sqrt(6) * time.sum() - row["held_time"]) < 1e-7


def test_sign_and_rotation_control():
    for L in (4, 8):
        controls = []
        for row in DATA["panels"]:
            if row["side"] != L:
                continue
            p = np.array([[u["return_change"], u["turn"]] for u in row["paths"]])
            means = []
            for bank in DATA["banks"]:
                y = float((16 * Q(bank["work"]) - 27) / 245)
                means.append(y * p[1] + (1 - y) * 31 / 287 * (p[2] + p[3]))
            np.testing.assert_allclose(means, row["mean"], atol=1e-14, rtol=0)
            diff = means[2] - means[0]
            np.testing.assert_allclose(
                diff, row["higher_minus_lower"], atol=1e-14, rtol=0
            )
            if row["angle"] == 90:
                assert diff[0] > 0 > diff[1]
                np.testing.assert_allclose(p[1], 0, atol=1e-14)
            else:
                controls.append(diff)
            assert all(m[0] < 0 < m[1] for m in means)
        a, b = np.mean(controls, axis=0)
        assert a < 0 < b
