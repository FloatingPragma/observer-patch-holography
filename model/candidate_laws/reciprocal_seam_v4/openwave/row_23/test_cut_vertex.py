"""Test the contact extrapolation, endpoint ambiguity and error gains."""

import json
import numpy as np

from . import cut_vertex as c

DATA = json.loads(c.OUT.read_bytes())


def test_signed_pitch_ports():
    ports = c.pack(list(c.ruler()))
    assert ports == DATA["pitch_ports"]
    scores = 2 * np.array(ports) / c.UNIT - 1
    signs = scores[:, ::2] + 1j * scores[:, 1::2]
    k = np.arange(4) * np.pi / 3
    np.testing.assert_allclose(
        signs, (5 / 6) * np.exp(1j * k[:, None] * [1, -1]), rtol=0, atol=2e-10
    )


def test_native_second_count():
    s, ids, _, _ = c.pair.setup()
    x = np.zeros(len(s.words))
    grid = ids[::2, 1::2]
    x[grid] = 1 / 6
    y = s.evolve(2, x)[grid]
    modes = np.fft.fft2(y) / 6
    held = [abs(modes[k, -k]) ** 2 for k in (1, 2, 3)]
    held.append(1 - np.sum(abs(y) ** 2))
    assert c.pack(held) == DATA["registered"]["observed"]
    w, g = c.infer(DATA["registered"]["ports"])
    np.testing.assert_allclose(g, np.pi / 4, rtol=0, atol=1e-10)
    np.testing.assert_allclose(
        w[c.X, c.Y], (abs(c.X - c.Y) - 1) / 36, rtol=0, atol=1e-9
    )


def test_training_and_controls():
    data = c.read()
    assert data["chart"] == DATA["chart"]
    assert data["previous_sha256"] == DATA["previous_sha256"]
    for key in ("registered", "nuisance", "seven"):
        row = data[key]
        for field, value in row.items():
            np.testing.assert_allclose(value, DATA[key][field], rtol=0, atol=2)
        np.testing.assert_allclose(
            np.array(row["cuts"]) / c.UNIT, 1 / 36, atol=2e-10, rtol=0
        )
        error = abs(np.subtract(row["forecast"], row["observed"])) / c.UNIT
        if key == "seven":
            assert min(error) > 0.0002
            assert row["max_residual"] / c.UNIT > 0.07999
        else:
            assert max(error) < 1e-9
            assert row["max_residual"] / c.UNIT < 1e-9
            np.testing.assert_allclose(
                np.array(row["corrected"]) / c.UNIT, 1 / 36, atol=2e-10, rtol=0
            )
    native = data["registered"]
    assert abs(native["observed"][2] - data["nuisance"]["observed"][2]) / c.UNIT > 0.005
    short = []
    for block in c.blocks()[1:]:
        if c.training(block):
            assert max(abs(c.X[block] - c.Y[block])) <= 5
        short.extend([c.training(block)] * (len(block) * (len(block) + 1) // 2))
    assert (sum(short), len(short)) == (84, 206)
    for key in ("registered", "seven"):
        np.testing.assert_allclose(
            np.array(data[key]["ports"])[short],
            np.array(native["ports"])[short],
            rtol=0,
            atol=1,
        )
    i, j = np.indices((c.N, c.N))
    planted = 0.08 * (abs(i - j) == 7)
    expected = 1 / 36 + c.vertex(planted)
    np.testing.assert_allclose(
        np.array(data["seven"]["corrected"]) / c.UNIT, expected, atol=4e-10, rtol=0
    )


def test_all_prices_and_noise():
    # Exact dyadic columns of the price reconstruction on all ordered pairs.
    cols = []
    for pair in c.PAIRS:
        w = np.zeros((c.N, c.N))
        w[pair] = 1
        cols.append(c.reconstruct(w)[1][c.X, c.Y])
    r = np.array(cols).T
    assert np.array_equal(r @ r, r)
    assert np.trace(r) == 32
    assert np.linalg.norm(r, np.inf) == 33
    assert np.linalg.norm(np.eye(len(r)) - r, np.inf) == 34
    i, j = np.indices((c.N, c.N))
    for k in range(c.N - 1):
        field = (i <= k) != (j <= k)
        cuts, w = c.reconstruct(field.astype(float))
        np.testing.assert_array_equal(cuts, np.arange(1, 10) == k)
        assert np.array_equal(w[c.X, c.Y], field[c.X, c.Y])
        if k in (0, 10):
            edge = 0 if k == 0 else 11
            assert np.array_equal(field[c.X, c.Y], (c.X == edge) | (c.Y == edge))
    # Polar projection, then conversion of the chord to the allowed phase arc.
    assert max(map(len, c.blocks())) == 4
    assert 2 * 4 * 2 * np.sqrt(2) * 2.25 / np.sin(2.25) < 66
    assert (2 * 33 * 132 + 2 * 8 * 66 + 2) * 1e-9 < 1e-5
