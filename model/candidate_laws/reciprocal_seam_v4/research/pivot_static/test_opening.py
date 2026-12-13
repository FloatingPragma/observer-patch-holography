"""Test what the same static energy accounts for across the actual strict write."""

from collections import defaultdict

import pytest

from ....reciprocal_seam.electric import repair_terms
from ..pivot_gate.circuit import Word, transfer
from .study import G


def act(launch):
    out = defaultdict(float)
    for (labels, f, collar), a in launch.items():
        out[labels, f, collar] += a * sum(x * x for x in f) / 108
        for m in range(6):
            i, k = (m - 1) % 6, (m + 1) % 6
            w = Word(labels[i], labels[m], labels[k], f[i], f[m])
            z = transfer(w)
            v, y = list(labels), list(f)
            v[i], v[m], v[k] = z.left, z.middle, z.right
            y[i], y[m] = z.f, z.g
            out[labels, f, collar] += G * a
            out[tuple(v), tuple(y), collar] -= G * a
    return out


def moments(v):
    assert sum(a * a for a in v.values()) == pytest.approx(1)
    hv = act(v)
    mean = sum(a * hv[w] for w, a in v.items())
    variance = sum((a - mean * v.get(w, 0)) ** 2 for w, a in hv.items())
    return mean, variance


@pytest.mark.parametrize("r", [-3, -2, -1, 0, 1, 3])
def test_sharp_double(r):
    before = {((6, 0, 0, 0, 0, 0), (r,) * 6, None): 1}
    after = {
        ((t.left, t.right) + (0,) * 4, (t.flux,) + (r,) * 5, t.collar): float(
            t.amplitude
        )
        for t in repair_terms(6, 0, r)
    }
    initial, spread = moments(before)
    final, width = moments(after)
    delta = (6 * r + 9) / 216
    assert spread == pytest.approx(0)
    assert final - initial == pytest.approx(2 * G + delta)
    assert width == pytest.approx(2 * G**2 + delta**2)
