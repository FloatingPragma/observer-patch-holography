"""Controls for the live receiver, full entropy and uniform bound."""

import json
from math import log

import numpy as np
from scipy.linalg import expm

from . import joint_answers as j


def same(x, y, atol=3e-13):
    np.testing.assert_allclose(x, y, atol=atol, rtol=0)


def test_first_mark_table():
    low, ref, high = (j.first(p) for p in (1 / 6, 1 / 3, 1 / 2))
    same(ref, (low + high) / 2)
    for x, a in np.ndindex(3, 3):
        order = list(dict.fromkeys([a, x, 0, 1, 2]))
        if a == x:
            diag, deriv = [14, 11, 11], [0, 2, 2]
        else:
            diag, deriv = [5, 8, 5], [-1, -1, 0]
        same(72 * ref[x, a][np.ix_(order, order)], np.diag(diag))
        slope = 6 * (high[x, a] - low[x, a])
        same(8 * slope[np.ix_(order, order)], np.diag(deriv))


def test_complete_replay():
    data = json.loads(j.OUT.read_bytes())
    now = j.report()
    for key in ("manifest_sha256", "stations", "scope"):
        assert data[key] == now[key]
    for key, value in now["bounds"].items():
        same(data["bounds"][key], value)
    assert 0.025 < now["bounds"]["lower"] < 0.026
    for name, trial in now["trials"].items():
        recorded = data["trials"][name]
        same(trial["mean_residual"], recorded["mean_residual"])
        same(trial["mean_match_slope"], recorded["mean_match_slope"])
        for row, expected in zip(
            [trial["aligned"], *trial["unbiased"]],
            [recorded["aligned"], *recorded["unbiased"]],
            strict=True,
        ):
            for key, value in row.items():
                same(value, expected[key])
            assert row["residual"] > now["bounds"]["lower"]
            assert row["minimum_blank_bin"] > 0
    same(now["trials"]["project"]["mean_match_slope"], 1 / 32)
    same(now["trials"]["erase"]["mean_match_slope"], 0)
    same(now["trials"]["next"]["mean_match_slope"], -1 / 64)


def test_two_match_bits_without_restarting():
    for sigma in j.resets().values():
        k = sum(np.diag(row)[i].real for i, row in enumerate(sigma)) - 1
        for p in (1 / 6, 1 / 3, 1 / 2):
            d = (p - 1 / 3) / 2
            h = sum(j.histogram(p, sigma, v) for v in j.bases()) / 4
            one = np.einsum("xyxk->", h) / 9
            two = np.einsum("xyjy->", h) / 9
            both = np.einsum("xyxy->", h) / 9
            same(one, 1 / 2 + d / 2)
            same(two, 1 / 2 + d * k / 64)
            same(both, 1 / 4 - k / 576 + d * (1 / 4 + k / 96))
            same(1 - one - two + 2 * both, 1 / 2 - k / 288 + d * k / 192)


def random_frame(seed):
    rng = np.random.default_rng(seed)
    return np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0]


def test_changed_frame_and_independent_joint_contraction():
    frame = random_frame(37)
    returns = np.array([j.ray(r) for r in random_frame(91)])
    answer = j.slopes(returns, frame)
    assert answer["residual"] > j.bounds()["lower"]
    # Contract DG and GH directly, retaining D and G until the end.
    a, b = j.flow.DG, j.flow.GH
    step = expm(1j * np.pi * b / 4) @ expm(1j * np.pi * a / 4)

    def entropy(offset, reset):
        p = 1 / 3 + 2 * offset
        expected = j.histogram(p, returns, frame)
        words = np.empty_like(expected)
        for x, y, i in np.ndindex(3, 3, 3):
            state = np.kron(j.first(p)[x, i], returns[i])
            if reset:
                state = j.colour.invariant(p) * np.trace(state)
            out = step @ np.kron(j.ray(frame[y]), state) @ step.conj().T
            reduced = out.reshape(9, 3, 9, 3).trace(axis1=0, axis2=2)
            words[x, y, i] = np.diag(frame.conj() @ reduced @ frame.T).real
        if not reset:
            same(words, expected)
        same(words.sum((2, 3)), 1)
        assert words.min() > 0
        return -np.sum(words * np.log(words)) / 9

    h = 1e-5
    for reset in (True, False):
        slope = (entropy(h, reset) - entropy(-h, reset)) / (2 * h)
        same(log(2) + slope, 0 if reset else answer["residual"], atol=1e-9)


def test_hidden_coherences_and_log_weights():
    # Verify the mean term without assuming commuting retained colours.
    for n in range(8):
        sigma = j.ray(random_frame(n)[1])
        delta = (j.UNIT - 3 * j.ray(random_frame(n + 8)[0])) / 8
        b = 1 / 12 + np.diag(sigma).real / 2
        g = np.log1p(0.25 / b)
        f = 3 * np.log(b) + g
        m = np.diag(f).astype(complex)
        raw = 0
        for i, k in np.ndindex(3, 3):
            if i != k:
                m[i, k] = (1j * (f[k] - f[i]) - g[i] - g[k]) * sigma[i, k]
            effect = j.ray(j.UNIT[i])
            blank = j.reader(j.BASE, sigma, effect)[k, k].real
            same(blank, b[k] + 0.25 * (i == k))
            raw += j.reader(delta, sigma, effect)[k, k] * log(blank) / 3
        same(raw, np.trace(delta @ m) / 12)
        assert abs(raw) < j.bounds()["mean_cost"]
