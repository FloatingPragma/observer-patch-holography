"""Check the phases, odd sign count, actual priorities and the tangent bound."""

import json
from math import pi, prod
from pathlib import Path

from mpmath import iv
import numpy as np

from ...runner import check
from . import alias as a


def test_tangents():
    for n, left, right in [(1, "0.2837", "0.2838"), (2, "0.5942", "0.5943")]:
        lo, hi = iv.mpf(left), iv.mpf(right)

        def slope(x):
            s = iv.sin(x)
            return n * n * s / ((n * n + s * s) * iv.sqrt(n * n + s * s))

        assert slope(lo) < 0.25 < slope(hi)
        m = n * (1 - n * iv.cos(lo) / iv.sqrt(n * n + iv.sin(lo) ** 2)) / (n * n + 1)
        assert hi / 4 - m < iv.mpf("0.034") * n


def test_alternatives():
    data = a.read()
    check(data, json.loads(Path(a.__file__).with_suffix(".json").read_bytes()))
    compact = data["trials"]["compact"]
    assert compact["mode_odd_mean"] < 0.11629 < 0.11951 < data["known_modes_odd_floor"]
    assert compact["mode_Q"] < 0.49617 < 0.51189 < data["all_split_Q_floor"]
    for i, (name, case) in enumerate(data["trials"].items()):
        assert case["reference"] > 0.00053
        assert (
            abs(case["total_phase"] - compact["total_phase"] - (2 * pi if i else 0))
            < 1e-13
        )
        assert abs(case["total_momentum"] - a.K - (i + 1 if i else 0) * pi) < 1e-13
        for field in ("sweep", "glide", "cell"):
            s = -1 if name == "opposite_glide" and field == "glide" else 1
            np.testing.assert_allclose(
                case[field], s * np.array(compact[field]), rtol=0, atol=1e-13
            )
        assert case["any_odd"] == 1 if i else case["any_odd"] < 0.106
        assert abs(sum(case["odd_count"]) - 1) < 1e-13
        # T is 1 on even and -i on odd. Its first four powers
        # reconstruct the distribution (counts 0,1,2,3 only).
        v = a.launch(case["groups"])
        q = v.copy()
        for m in range(4):
            actual = np.vdot(v, q)
            assert (
                abs(
                    actual
                    - sum(p * (-1j) ** (m * j) for j, p in enumerate(case["odd_count"]))
                )
                < 1e-13
            )
            q = a.layer(q)
        if i:
            assert abs(case["odd_mean"] - case["mode_odd_mean"]) < 1e-12
            assert prod(1 - a.odd(n, p) for n, p in case["groups"]) < 1e-13


def test_actual_priorities():
    """Undo the alignment, run one actual sweep, then reapply the analyser."""
    chart = a.branch.inertia.apparatus(False)
    prefix, parity = a.branch.inertia.align(chart["priority"])
    assert parity == 0
    rt = prefix[::-1] + chart["layers"] + prefix
    lo, hi = a.START, a.START + a.WIDTH - 1
    for layer in rt:
        lo -= int(lo - 1 in layer)
        hi += int(hi in layer)

    def rank(i, j, k):
        return i + j * (j - 1) // 2 + k * (k - 1) * (k - 2) // 6

    # Enumerate configurations by highest occupied holder first.
    n = hi - lo + 1
    x, y, z = np.transpose(
        [(i, j, k) for k in range(2, n) for j in range(1, k) for i in range(j)]
    )
    np.testing.assert_array_equal(rank(x, y, z), np.arange(len(x)))
    trials = a.families()
    v = np.zeros((len(x), len(trials) + 1), complex)
    incoming = rank(*(np.array(a.WORDS).T + a.START - lo))
    v[incoming, 0] = len(incoming) ** -0.5
    for h, params in enumerate(trials.values(), 1):
        v[incoming, h] = a.launch(params)
    for turn, layer in enumerate(rt):
        active = np.zeros(len(chart["sites"]), bool)
        active[layer] = True
        for p, free, step in [
            (x, x + 1 < y, np.ones_like(x)),
            (y, y + 1 < z, y),
            (z, z + 1 < n, z * (z - 1) // 2),
        ]:
            left = np.flatnonzero(free & active[lo + p])
            right = left + step[left]
            change = (0.5 - 0.5j if turn < len(prefix) else 0.5 + 0.5j) * (
                v[left] - v[right]
            )
            v[left] -= change
            v[right] += change
    out = v[rank(*(np.array(a.HOME) + a.START - lo))]
    for h, params in enumerate(trials.values(), 1):
        case = a.trial(params)
        prob = abs(out[0] + a.branch.PHASES * out[h]) ** 2 / case["weights"]
        np.testing.assert_allclose(prob, case["probabilities"][-1], rtol=0, atol=1e-13)
