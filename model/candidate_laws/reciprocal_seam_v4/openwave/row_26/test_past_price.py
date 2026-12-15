"""Full marginal checks and independent decoder tests for the two central sites."""

import json
import numpy as np
from . import past_price as r


def test_unread_single_pairs():
    assert r.NORM == 33
    vals = np.eye(4) * 972
    for t, x in r.stops():
        assert np.array_equal(x, x.conj().T)
        assert x.trace() == 0
        if t == 2:
            assert np.array_equal(x, r.witness())
        if t in (1, 2):
            # Even the complete letter histogram in one shared basis agrees.
            assert not np.any(x.diagonal())
            eye = np.eye(27).reshape((3,) * 6)
            a = eye.swapaxes(0, 1).reshape(27, 27)
            b = eye.swapaxes(1, 2).reshape(27, 27)
            d = 0.5j * (b @ a - a @ b)
            for k, loc in enumerate(((1, 2, 3), (4, 3, 2))):
                block = r.marginal(x, loc)
                assert np.array_equal(block, 81 * (-1) ** k * d)
                far = eye.swapaxes(0, 2).reshape(27, 27)
                even = (np.eye(27) + far) / 2
                hit = even / np.sqrt(2)
                miss = np.eye(27) - even + hit
                after = hit @ block @ hit + miss @ block @ miss
                z = r.m.e.labels("BA"[t % 2])
                rates = (z.conj().T @ after @ z).diagonal().real
                gap = abs(rates[18:26].sum() - rates[10:18].sum())
                assert abs(gap / 972 - np.sqrt(2 / 3)) < 1e-13
        if 0 <= t <= 3:
            for pair in r.PAIRS:
                assert not np.any(r.marginal(x, pair))
            assert np.array_equal(r.scores(x, t % 2), vals[3 - t] - vals[t])
        else:
            assert r.odd(x, r.PAIRS[0, 1]) == 486 * (-1 if t == -1 else 1)
            assert r.odd(x, r.PAIRS[4, 5]) == -r.odd(x, r.PAIRS[0, 1])


def test_emission_and_entropy():
    saved = json.loads(r.OUT.read_bytes())
    got = r.report()
    beta = float(r.s.calibration()[2])
    for t in (1, 2):
        raw, deposit = [
            np.array(a["stops"][str(t)].pop("label_frequencies")) for a in (got, saved)
        ]
        assert abs(raw - deposit).max() <= 1
        labels = raw / r.SCALE
        assert np.min(labels) > 0
        labels = labels / labels.sum(axis=2, keepdims=True)
        h = -(labels * np.log(labels)).sum(axis=2)
        means = labels @ np.repeat(r.m.e.VALUES, r.m.e.RANKS)
        for side in range(2):
            sign = (-1) ** (t + side)
            centre = means[side, 1]
            np.testing.assert_allclose(
                means[side] - centre,
                sign * np.array([-1, 0, 1]) / 9900,
                rtol=0,
                atol=2e-10,
            )
            assert h[side, 1] - h[side, 1 - sign] > beta / 9900
            assert h[side, 1 + sign] - h[side, 1] > 0.000121
    assert saved == got


def test_past_decoder_all_inputs():
    # Test both complete Hermitian operators, pulling each score back to the
    # earlier A. Only the actual free layers act between the stopped copies.
    identity = np.eye(729)
    p = [(identity - identity[r.PAIRS[j, j + 1]]) / 2 for j in range(5)]
    for t in (1, 2):
        begin = -1

        def pull(x, u):
            for j in reversed(range(begin, u)):
                x = r.step(x, j % 2, -1)
            return x

        def active(j, u):
            return pull(p[j], u)

        lhs = []
        for j in (2, 3):
            a = j - (j - t) % 2
            f = 2 * j - a - 1
            lhs.append(pull(p[a] + 2 * r.exchange(p[f], a, -1), t))
        predicted = []
        for e in ([0, 1, 2, 3, 4], [4, 3, 2, 1, 0]):
            if t == 1:
                y = (
                    2 * active(e[0], -1)
                    + active(e[1], -1)
                    - active(e[0], 0)
                    + active(e[2], 0)
                )
            else:
                y = (
                    2 * active(e[4], -1)
                    + active(e[3], -1)
                    - active(e[4], 0)
                    + active(e[2], 0)
                    - active(e[3], 1)
                    + active(e[1], 1)
                )
            predicted.append(y)
        assert np.array_equal(lhs, predicted)
        data = {u: [pull(x, u) for x in p] for u in (-1, 1)}
        assert np.array_equal(lhs, r.earlier(data, t))


def test_prepared_pairs():
    # Sum unnormalised coherent word-pair successes, including fixed words.
    # K=(I+zP)/2. Average over the two choices of reflection and A.
    idx = r.WORDS
    rev = r.index("543210")
    for sign in (-1, 1):
        total = np.zeros((729, 729), complex)
        for word, coeff in r.TERMS:
            w = abs(coeff)
            # Columns of P are input words. Use the inverse slot permutation.
            inv = np.argsort(list(map(int, word)))
            j = np.indices((3,) * 6).reshape(6, -1)[inv].T @ 3 ** np.arange(5, -1, -1)
            for turn in (0, 1):
                for reflect in (0, 1):
                    z = (
                        sign * (-1) ** (turn + reflect) * (coeff / w).conjugate()
                        if turn
                        else sign * (-1) ** reflect * coeff / w
                    )
                    v = rev if reflect else idx
                    x = np.zeros_like(total)
                    x[v, v] += w
                    x[v[j], v[j]] += w
                    x[v[j], v] += w * z
                    x[v, v[j]] += w * z.conjugate()
                    total += r.step(x, 1) if turn else x
        assert np.array_equal(total / 8, r.NORM * np.eye(729) + sign * r.witness())
