"""Independent displacement propagation and event-only rate comparisons."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.proper_frequency.measure import (
    DISK,
    HERE,
    N,
    fringe,
)


def test_weyl_sequence():
    theta = np.array((0.08, 0.36, 0.97))
    d = np.array([0.1, -0.08, 0.35])
    impulses = {0: d[::-1], 2: -2 * d[::-1], 8: d}
    rate = -0.02
    time = np.arange(16)
    wave = np.zeros((len(time), len(theta)), dtype=complex)
    for j, value in impulses.items():
        wave[j:] += value * np.exp(-1j * time[: len(time) - j, None] * theta)
    expected = fringe(
        rate, d, np.cos(time[:, None] * theta), np.sin(time[:, None] * theta), wave.imag
    )

    def kick(x, a):
        return x + a, -a @ x.imag

    # Compare each raw complex fringe with the independent chronological product.
    for col, (ordering, polarity) in enumerate(((1, 1), (1, -1), (-1, 1), (-1, -1))):
        split = ordering * d
        held = np.zeros_like(d, dtype=complex)
        moved = held + split
        phi = 0
        for t in time:
            closed, c = kick(moved, -split)
            z = np.exp(
                1j * (phi - c)
                - np.linalg.norm(closed - held) ** 2 / 2
                + 1j * np.vdot(closed, held).imag
            )
            assert abs(z - expected[t, col]) < 1e-13
            a = polarity * impulses.get(t, 0 * d)
            held, x = kick(held, a)
            moved, y = kick(moved, a)
            phi += x - y + ordering * rate
            held *= np.exp(-1j * theta)
            moved *= np.exp(-1j * theta)

    # Each polarity separately is sensitive. Reversing just the split is insufficient.
    assert abs(expected[4, 0] - expected[4, 1]) > 1e-3
    np.testing.assert_allclose(
        expected[:, 0] * expected[:, 1] / (expected[:, 2] * expected[:, 3]),
        np.exp(4j * rate * time),
        atol=1e-13,
    )


def interval(x, y):
    a, b = x["mean"], y["mean"]
    u, v = x["error"], y["error"]
    return np.array([(a - u) / (b + v), (a + u) / (b - v)])


def test_received_marks():
    out = json.loads((HERE / "readings.json").read_text())
    assert out["N"] == N
    rows = {}
    for entry in out["rows"]:
        f = entry["face"]
        rows[f, entry["word"]] = entry
        first, last = out["records"][str(f)]
        duration = last["mark"] - first["mark"]
        assert duration == out["emitter"]["crossings"]
        assert abs(first["change"] - last["change"]) <= 2
        # The crossed stock gains three thirds at the first end.
        prediction = -3 * np.sum(entry["seam"], axis=1) * duration / 108e9
        recorded = np.asarray(entry["received_phase"])
        assert (
            np.max(abs(prediction - recorded)) < entry["error"] + duration * 3 / 108e9
        )
        z = 2 * np.asarray(entry["endpoint_counts"]) / N - 1
        z = z[..., 0] + 1j * z[..., 1]
        assert np.min(abs(z)) > DISK
        q = z[:, :, 0] * z[:, :, 1] / (z[:, :, 2] * z[:, :, 3])
        np.testing.assert_allclose(
            np.angle(q[:, 0] / q[:, 1] * np.exp(-4j * recorded)), 0, atol=1e-9
        )
    for near, far in ((4, 14), (14, 9), (4, 9)):
        x, y = rows[near, 0], rows[far, 0]
        diff = np.subtract(y["received_phase"], x["received_phase"])
        assert max(diff) > 0.001 and min(diff) < -0.001
        p = interval(y, x)
        q = interval(rows[far, 1], rows[near, 1])
        assert 1 < p[0] < p[1] < q[0] < q[1]
    assert rows[9, 0]["angle"] == 30
