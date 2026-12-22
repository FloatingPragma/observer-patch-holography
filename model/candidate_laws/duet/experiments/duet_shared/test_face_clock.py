"""Independent checks of the local face-word comparison."""

from math import exp

import numpy as np
import pytest

from . import echo_clocks, face_clock, face_read, face_trial, flight, outside


@pytest.mark.parametrize("name", flight.LAWS)
def test_marginals_and_absorption(name):
    shared = name == "duet_shared"
    a, k, b, e = face_clock.instrument(name)
    assert np.allclose(e.sum(axis=0), 1)
    for h in range(10, 15):
        tick = [word for word in range(32) if word & (1 << (h - 10))]
        expected = [
            echo_clocks.Q if h in pair else echo_clocks.P for pair in outside.PAIRS
        ]
        assert np.allclose(e[tick].sum(axis=0), expected)
    # Sum all visits at face questions by the embedded kernel.
    visits = a @ k @ np.linalg.inv(np.eye(len(b)) - k)
    p, q = echo_clocks.P, echo_clocks.Q
    r = 1 if shared else q / p
    assert np.allclose(visits.sum(axis=1), 19 / (6 * r * p * q / 600) / 48)
    edges = list(map(outside.PAIRS.index, outside.links()))
    assert np.allclose(
        visits / visits.sum(axis=1)[:, None], a[:, edges] @ outside.forward(shared)
    )
    assert np.allclose(a @ b + visits @ b, 1)


@pytest.mark.parametrize("name", flight.LAWS)
def test_single_and_double_words(name):
    a, k, b, e = face_clock.instrument(name)
    pages = [(29, 17), (), *[(w,) for w in range(32)], (12, 12, 30), ()]
    scores = np.exp(face_clock.scores(name, pages))
    assert np.allclose(scores[[1, -1]], 1)
    assert np.allclose(scores[2:34].sum(axis=0), 1)
    for page, row in zip(pages, scores, strict=True):
        terminal = b
        for word in reversed(page):
            terminal = k @ (e[word] * terminal)
        baseline = a @ np.linalg.matrix_power(k, len(page)) @ b
        assert np.allclose(row, (a @ terminal) / baseline, atol=1e-14, rtol=1e-10)
    # Every arm has the same count law, independently of the face words.
    for n in (0, 1, 2, 100):
        x, y = a @ np.linalg.matrix_power(k, n) @ b
        assert x == pytest.approx(y, abs=0, rel=1e-10)


def test_pair_swap_and_redaction():
    front = tuple(range(10, 15))
    raw = [
        ("face", 3, 1, front, [1, 0, 1, 0, 0], None, [6] * 5, [6] * 5, None),
        ("reserve", 0, 1, [10, 11], [0, 1], None, [7, 6], [7, 6], None),
        ("face", 3, 0, front, [0, 0, 0, 0, 1], None, [6] * 5, [6] * 5, None),
    ]

    def read(rows):
        return face_clock.words(face_read.deliver(rows, face_trial.FRONT))

    assert read(raw) == (5, 16)
    stripped = [(t[0], None, None, t[3], t[4], None, [], [], None) for t in raw[::2]]
    assert read(stripped) == read(raw)
    assert read(raw[::-1]) == (16, 5)
    first, second = (31, 31), (28,)
    plus = face_clock.score_panel([first, second])
    minus = face_clock.score_panel([second, first])
    for name in flight.LAWS:
        assert exp(plus[name]["log_pair_e"]) + exp(
            minus[name]["log_pair_e"]
        ) == pytest.approx(2)
