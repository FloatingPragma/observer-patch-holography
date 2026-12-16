"""Check the earliest channel, including the local reference arm."""

from collections import defaultdict
import json

import numpy as np

from . import priority_phase as p


def test_calendar_echo():
    data = p.report()
    receipt = json.loads(p.OUT.read_text())
    for name in ("clear", "blank", "live"):
        for i, row in enumerate(data[name]):
            for key, item in row.items():
                np.testing.assert_allclose(
                    item, receipt[name][i][key], rtol=0, atol=3e-13
                )
            length = row["links"]
            assert row["first_out"] == length
            assert row["first_back"] - 1 == 5 * length
            assert row["early_max"] < 1e-14
            if name != "live":
                z = complex(*row["echo"])
                np.testing.assert_allclose(
                    z, (1 - 1j) / 2 * (0.5j) ** length, atol=1e-14
                )
                assert abs(abs(z) ** 2 - 2 ** (-2 * length - 1)) < 1e-14

    def echoes(name):
        return np.array([complex(*z["echo"]) for z in data[name]])

    a, b, c = echoes("clear")
    assert abs(c * a * a - b**3) < 1e-14
    t, u, v = echoes("live") / echoes("blank")
    assert u.imag < -0.0024
    assert abs((v * t * t / u**3).imag) > 0.002
    for ratio, row in zip((t, u, v), data["live"], strict=True):
        assert abs(ratio) ** 2 <= row["sender_one"] * (2 - row["sender_one"])


def test_one_link_by_words():
    # Complete local word evolution. No reduction to the tagged path.
    home = 71
    j = 6
    x = np.zeros((200, 1), complex)
    x[home : home + 2, 0] = [0.5, 0.5j]
    record = p.run(x, home, 1)
    for phase, xy in zip((1, -1), record["xy"], strict=True):
        v = defaultdict(complex)
        for index, amp in ((None, 1 / np.sqrt(2)), (j, 0.5), (j + 1, 0.5j)):
            word = [1] * 13
            if index is not None:
                word[index] = 2
            if index == j:
                v[tuple(word)] += amp
            else:
                for colour in (1, 3):
                    word[j] = colour
                    v[tuple(word)] += amp / np.sqrt(2)
        for t in range(6):
            for edge in p.w.calendar()[0][t % 5]:
                i = edge - home + j
                if not 0 <= i < 12:
                    continue
                new = defaultdict(complex)
                for word, amp in v.items():
                    swap = list(word)
                    swap[i], swap[i + 1] = swap[i + 1], swap[i]
                    new[word] += amp / (1 + 1j)
                    new[tuple(swap)] += 1j * amp / (1 + 1j)
                v = new
            if t == 0:
                for word in v:
                    if word[j + 1] == 3:
                        v[word] *= phase
        # Direct X, Y measurement on words with the same exterior.
        for sign, expected in zip((1, 1j), xy, strict=True):
            z = 0
            for word, amp in v.items():
                if word[j] == 1:
                    other = v.get(word[:j] + (3,) + word[j + 1 :], 0) / sign
                    z += (abs(amp + other) ** 2 - abs(amp - other) ** 2) / 2
            np.testing.assert_allclose(z, expected, rtol=0, atol=1e-14)
