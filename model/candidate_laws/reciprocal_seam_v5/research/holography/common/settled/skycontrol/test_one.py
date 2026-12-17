import json
from pathlib import Path

import numpy as np

from . import one


def test_replay():
    from ..journey.test_readings import assert_same

    assert_same(
        one.run(), json.loads(Path(__file__).with_name("result.json").read_text())
    )


def test_terminal_routing():
    assert [one.regional(i, True) for i in range(6)] == [
        (1, 0),
        (1, 1),
        (0, 1),
        (0, 1),
        (0, 0),
        (0, 0),
    ]
    assert [one.regional(i, False) for i in (4, 5)] == [(0, 0), (0, 1)]


def test_conditional_transfer():
    for word, expected in zip(one.WORDS, [23 / 64, 55 / 64], strict=True):
        num = one.integer(word)
        assert sum(num) == 1 and 1 - num[1] == expected

    def f(u, shown):
        data = np.array([[1 - 23 / 64, 23 / 64], [1 - 55 / 64, 55 / 64]])
        data *= np.array([[1 - u], [u]])
        g = data if shown else data.sum(axis=0)
        # Full regional register plus the four completions on the blank arm.
        p = np.concatenate((g[..., 1].ravel(), np.repeat(g[..., 0].ravel() / 4, 4)))
        return -p @ np.log(p) + g[..., 1].sum() * np.log(4)

    for exposed, want in ((False, 0), (True, one.run()["visible_hit_residual"])):
        d = (f(9 / 32 + 1e-5, exposed) - f(9 / 32 - 1e-5, exposed)) / 2e-5
        assert abs(d - want) < 1e-8
