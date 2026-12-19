"""Separate rank, sensitivity and volume checks on the saved meter triples."""

import json
import numpy as np
from scipy.special import chndtrinc
from . import rank

HERE = rank.HERE


def test_signed_det_and_null_floor():
    doc = json.loads((HERE / "result.json").read_bytes())
    with np.load(HERE / "vectors.npz") as x:
        held, pilot, pick, q = [x[k] for k in ("held", "calibration", "keep", "q")]
        info = json.loads((HERE / "runs/0/home.json").read_bytes())
        t, h, net, slots, _ = rank.events(info)
        np.testing.assert_array_equal(x["t"], t[pick] + 1)
        np.testing.assert_array_equal(x["homes"], h[pick])
        np.testing.assert_array_equal(q, net[pick])
        assert len(np.unique(1920 * t[:, None] + slots)) == 3 * len(t)
    one = np.ones((3, 3)) / 3
    P = np.eye(3) - one

    def det(data):
        return np.linalg.det(P @ data @ P + one)

    forecast = det(pilot)
    np.testing.assert_array_equal(pick, np.argsort(-abs(forecast))[:2048])
    signs = np.sign(forecast[pick])

    def confirm(sample, orient, expected):
        new = det(sample)
        np.testing.assert_allclose(orient @ new, expected["signed"])
        norm = ((P @ sample @ P) ** 2).sum()
        for k, value in (
            ("plus", norm / 2 + orient @ new),
            ("minus", norm / 2 - orient @ new),
            ("power", (sample**2).sum()),
        ):
            row = expected[k]
            np.testing.assert_allclose(value / 3, row["score"])
            for side, a in (("lower", 1 - rank.TAIL), ("upper", rank.TAIL)):
                exact = 3 * chndtrinc(row["score"], row["df"], a)
                np.testing.assert_allclose(exact, row[side], rtol=1.0e-7, atol=1.0e-6)

    confirm(held[:, :3], signs, doc["comparison"])
    confirm(held[:, 1:], signs, doc["blank"])
    for j in (-1, 1):
        confirm(held[q == j, :3], signs[q == j], doc["offsets"][str(j)])
    row = doc["comparison"]
    np.testing.assert_allclose(
        (2 * row["interval"][0] / row["power"]["upper"]) ** 2 / 3, row["null_floor"]
    )
    assert row["null_floor"] > 0.00512 and doc["blank"]["singular_floor"] == 0


def test_gravity_algebra():
    # Three electric vectors obtained by rotations of the same E,B pair.
    # The cross terms of the two vectors cannot create a third direction.
    E = np.array([0.8, -0.1, 0.9])
    B = np.array([0.4, 0.6, 0.3])
    angle = np.array([0, 0.5, 2.1])[:, None]
    e = np.cos(angle) * E + np.sin(angle) * B
    b = -np.sin(angle) * E + np.cos(angle) * B
    assert abs(np.linalg.det(e)) < 1.0e-14

    def gram(u, v):
        return np.outer(u, u) + np.outer(v, v)

    for a, c in zip(e, b):
        np.testing.assert_allclose(gram(a, c), gram(E, B))
        np.testing.assert_allclose(np.cross(a, c), np.cross(E, B))
    # A linear meter plus an unknown zero can defeat the one-event rank argument.
    assert abs(np.linalg.det(e + [1.0, 0.0, 0.0])) > 0.1
    # For actual independent vectors verify the bound with a nonorthogonal meter.
    e[1] = [1, 0, 0]
    K = np.array([[1.0, 0.1, 0.4], [-0.5, 2.0, 0.5], [0.0, 0.0, 1.2]])
    s = np.linalg.svd(e @ K.T, compute_uv=False)[-1]
    n = np.cross(E, B)
    n /= np.linalg.norm(n)
    assert max(abs(e @ n)) >= s / (np.sqrt(2) * np.linalg.norm(K, 2))


def test_shell_readings():
    doc = json.loads((HERE / "shell.json").read_bytes())
    for name, group in [("shell", "track"), ("other", "charges")]:
        with np.load(HERE / f"{name}.npz") as m:
            if name == "shell":
                np.testing.assert_array_equal(m["t"], np.arange(202, 317))
            for key, sub in [(group, slice(None)), (group + "_change", m["q"] != 0)]:
                a, b, c = m["pilot"][:, sub]
                d, f, g, j = m["held"][:, sub]
                x, y = m["repeat"][:, sub]
                for label, u, v, scale in [
                    ("main", 2 * a - b - c, 2 * d - f - g, 18),
                    ("first", a - b, d - f, 6),
                    ("other", a - b, x - y, 6),
                    ("blank", 2 * a - b - c, g - j, 6),
                    ("combined", a - b, d - f + x - y, 12),
                ]:
                    # Subtract any response shared by the three apertures.
                    w = np.einsum(
                        "ij,bj->bi", np.eye(3) - np.ones((3, 3)) / 3, u
                    ).ravel()
                    score = w @ v.ravel() / np.sqrt(scale * (w @ w))
                    np.testing.assert_allclose(score, doc[key][label]["z"])
    assert doc["track_change"]["combined"]["z"] > 5
    assert doc["track_change"]["main"]["z"] < 5
    assert doc["track"]["blank"]["z"] < 1
