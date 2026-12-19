"""Independent checks of meter orientation, covariance, ranks and first transfers."""

import json
from itertools import product
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import ndtr
from ...unison_weave.transport import face
from ..local_signal import local, one_home
from . import packet, read


def test_report():
    expected = json.loads((packet.HERE / "results.json").read_text())

    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, float):
            np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)
        else:
            assert a == b

    check(read.report(), expected)


def test_noise_and_slots():
    _, corners, peers, _, matrix = packet.chart()
    info = dict(faces=corners.tolist(), neighbors=peers.tolist())
    checked = np.zeros_like(matrix)
    for v in np.unique(corners):
        cycle = face(info, v)
        for i, j in cycle:
            for a, b, sign in [(i, j, -1), (j, i, 1)]:
                checked[a, peers[a] == b, corners[a] == v] = 2 * sign / len(cycle)
    np.testing.assert_array_equal(matrix, checked)
    noise = 39 / 25 * checked @ checked.transpose(0, 2, 1)
    d = 1.5 * np.eye(3) - 1.25 * noise
    assert np.linalg.eigvalsh(d).min() > 0.65
    for _, data in packet.load():
        t, h, _ = data["rows"].T
        assert len(
            np.unique((1280 * t[:, None].astype(int) + corners[h]).ravel())
        ) == 3 * len(t)


def test_home_zero():
    # Use a separate earlier extraction of all original measurements at 0.
    for key, d in packet.load():
        with np.load(one_home.ROOT / (key + ".npz")) as f:
            o, g, k = local.collect(**f)
            actual = read.answer(d["rows"], d["labels"], d["outcome"])
            selected = np.flatnonzero(d["rows"][:, 1] == 0)
            assert len(selected)
            for j in selected:
                t, _, q = d["rows"][j]
                assert t >= 4
                np.testing.assert_allclose(o[t - 3 : t], d["opening"][j])
                np.testing.assert_allclose(k[t - 3 : t], d["kick"][j])
                np.testing.assert_array_equal(
                    np.diff(g[t - 3 : t + 1], axis=0), d["gain"][j]
                )
                np.testing.assert_array_equal(f["word"][t], d["outcome"][j])
                out = 12 if q < 0 else 68
                hits = np.flatnonzero(f["word"][t] == out)
                peers = packet.chart()[2][0]
                expected = np.zeros(3)
                if len(hits):
                    expected[peers == f["lab"][t, hits[0]]] = 1
                np.testing.assert_array_equal(expected, actual[j])


def test_exact_sign_list_and_bad_contact():
    # One outgoing contact per distinct fair-bit list or a stay.
    counts = np.zeros(4)
    rows = np.array([[2, 0, -1]])
    peers = packet.chart()[2][[0]]
    for bits in product((0, 1), repeat=3):
        y = np.full((1, 3), 10)
        if any(bits):
            j = bits.index(1)
            y[0, j:] = 40
            y[0, j] = 12
        got = read.answer(rows, peers, y)
        counts[:3] += got[0]
        counts[3] += not got.any()
    np.testing.assert_array_equal(counts, [4, 2, 1, 1])
    with pytest.raises(ValueError):
        read.answer(rows, peers, np.array([[0, 10, 10]]))


def independent(mean, d, i):
    # Independent integration over one Gaussian difference at a time.
    op = np.delete(np.eye(3)[i] - np.eye(3), i, axis=0)
    a, b = op @ mean
    v = op @ d @ op.T
    s, t = np.sqrt(np.diag(v))
    rho = v[0, 1] / s / t

    def high(x, y):
        def prob(z):
            return (
                np.exp(-z * z / 2)
                * ndtr((y / t + rho * z) / np.sqrt(1 - rho * rho))
                / np.sqrt(2 * np.pi)
            )

        return quad(prob, -x / s, np.inf, epsabs=1e-13, epsrel=1e-13)[0]

    upper, lower = high(a, b), high(-a, -b)
    return 0.5 * upper + 0.125 * lower + 0.25 * (1 - upper - lower)


def test_gaussian_prediction():
    for _, p in packet.load():
        rows = p["rows"][:12]
        t, h, q = rows.T
        x = (p["opening"] + p["gain"] + p["kick"])[:12, 1:].mean(1) + (
            p["gain"] + p["kick"]
        )[:12, 2] / 2
        m = packet.chart()[4][h]
        cov = 1.5 * np.eye(3) - 1.25 * (39 / 25) * (m @ m.transpose(0, 2, 1))
        mean = x * q[:, None]
        expected = [
            [independent(a, d, i) for i in range(3)]
            for a, d in zip(mean, cov, strict=True)
        ]
        args = [p[k][:12] for k in ("rows", "opening", "kick", "gain")]
        got = read.forecast(*args)[-1]["native"]
        np.testing.assert_allclose(got, expected, atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            got, read.rank_prob(mean, cov, degree=128), atol=1e-13, rtol=0
        )
