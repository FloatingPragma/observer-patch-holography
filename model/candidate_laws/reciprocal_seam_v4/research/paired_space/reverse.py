"""Independent backward calculation of all contrasts from terminal effects."""

import json
from pathlib import Path

import numpy as np

from .echo import inputs

SHAPE = (3,) * 12
D = np.eye(3)


def pull(effect, k):
    for edge in reversed(range((k + 1) % 2, 5, 2)):
        # U† E U for U=(1+i Swap)/(1+i)
        tmp = effect + 1j * effect.swapaxes(6 + edge, 7 + edge)
        effect = (tmp - 1j * tmp.swapaxes(edge, edge + 1)) / 2
    return effect


def replace(effect, site, diff, gate):
    view = np.moveaxis(effect, (site, 6 + site), (0, 1))
    partial = sum(diff[q] * view[q, q] for q in range(3))
    result = np.zeros_like(view)
    for q in range(3):
        result[q, q] = partial * gate[q]
    return np.moveaxis(result, (0, 1), (site, 6 + site))


def compare(i, j, t, early=False):
    n = abs(i - j)
    end = t + 2 * n + 1 - int(early)
    eye = np.eye(729).reshape(SHAPE)
    y = np.array([0.0, 0.0, 1.0])
    x = np.array([0.0, 1.0, 0.0])
    effect = eye * y.reshape((1,) * i + (3,) + (1,) * (11 - i))
    for k in reversed(range(t + n + 1, end)):
        effect = pull(effect, k)
    effect = replace(effect, j, y - 1 / 3, np.ones(3))
    if early:
        assert np.max(abs(effect)) < 1e-13
        return None
    effect = pull(effect, t + n)
    temp = np.moveaxis(effect, (j, 6 + j), (0, 1))
    res = np.zeros_like(temp)
    res[1, 1] = temp[1, 1]
    effect = np.moveaxis(res, (0, 1), (j, 6 + j))
    for k in reversed(range(t, t + n)):
        effect = pull(effect, k)
    return replace(effect, i, x - 1 / 3, np.ones(3)).reshape(729, 729)


def verify():
    ref, change = inputs()
    pairs = json.loads(Path(__file__).with_name("echo.json").read_bytes())["pairs"]
    for pair in pairs:
        i, j = pair["indices"]
        t = pair["launch_hit_reply_return"][0]
        compare(i, j, t, early=True)
        effect = compare(i, j, t)
        for sign, arm in pair["arms"].items():
            val = np.sum(effect.T * (ref + int(sign) * change))
            np.testing.assert_allclose(val, arm["contrast"], rtol=0, atol=1e-13)
    print("30 directed controls and all 90 signed return contrasts verified")


if __name__ == "__main__":
    verify()
