"""Direct small-window word replay, including coherent colour alternatives."""

from functools import cache
from itertools import permutations
import json

from flint import ctx
import numpy as np
from scipy.linalg import expm

from . import packed_front as f


@cache
def colours():
    words = sorted(set(permutations("112233")))
    swaps = [
        [words.index(w[:i] + w[i : i + 2][::-1] + w[i + 2 :]) for w in words]
        for i in range(5)
    ]

    def sign(a, b, c):
        return (a - b) * (b - c) * (c - a) // 2

    v = np.array([sign(*map(int, w[:3])) * sign(*map(int, w[3:])) for w in words])
    return swaps, v / 6


@cache
def column(before, after):
    m = np.diag([before**2, after**2]) / 108
    m += np.pi / 4 * np.array([[1, -1], [-1, 1]])
    return expm(-1j * m)[:, 0]


def replay(side, x, distance, stop, omit=False, gap=0):
    """End the corridor at its shortest possible length, keeping the same slots.

    After each gate discard only words with too few remaining visits on
    that bond to supply the four required terminal occupations to its left.
    """
    a, b, incoming = ("U", "D", 0) if side == "N" else ("D", "U", -3)
    q = {"C": 1, "D": -3, "U": 0, ".": 0}
    swaps, v = colours()
    start = "." * (distance + 3) + f"CC{a}CC{b}CC{b}"
    times = f.route()[2][x - distance - 3 : x + 8]
    amplitudes = {start: v.astype(complex)}
    for step in range(1, stop + 1):
        keys = [k for k, h in enumerate(times) if h == 1 + (step - 1) % 7]
        # All inactive electric prices, then the absolute two-word blocks.
        for w in amplitudes:
            field = incoming + np.cumsum([q[u] for u in w[:-1]])
            field[keys] = 0
            amplitudes[w] *= np.exp(-1j * (field @ field) / 108)
        for k in reversed(keys):
            new = {}
            for w, y in amplitudes.items():
                e = incoming + sum(q[u] for u in w[:k])
                left, right = w[k : k + 2]
                initial, final = e + q[left], e + q[right]
                if left == right:
                    if left == "C":
                        j = w[:k].count("C")
                        if not (omit and j == 2):
                            y = (y + 1j * y[swaps[j]]) / (1 + 1j)
                    new[w] = np.exp(-1j * initial**2 / 108) * y
                else:
                    stay, hop = column(initial, final)
                    other = w[:k] + right + left + w[k + 2 :]
                    new[w] = new.get(w, 0) + stay * y
                    new[other] = new.get(other, 0) + hop * y
            amplitudes = {
                w: y
                for w, y in new.items()
                if k + 1 - w[: k + 1].count(".") + (stop - step) // 7 >= min(k + 1, 4)
            }
    screened = np.array(
        [
            y
            for w, y in amplitudes.items()
            if sorted(w[:4]) == list("CCC" + b) and w[4 : 4 + gap] == "." * gap
        ]
    )
    if not len(screened):
        return 0, 0
    return np.sum(abs(screened) ** 2), np.sum(abs(screened @ v) ** 2)


def test_unread_gates_and_colour_control():
    with ctx.workprec(160):
        for side in "NP":
            load, onward = f.factors(side)
            hit = float(load * onward**4)
            for omit in (False, True):
                exact = [hit, hit if omit else 5 * hit / 9]
                np.testing.assert_allclose(
                    replay(side, 445, 1, 23, omit), exact, rtol=3e-13, atol=0
                )
            assert replay(side, 444, 1, 22) == (0, 0)
            gap_hit, gap_both = replay(side, 328, 5, 32, gap=4)
            full = float(load * onward**8)
            assert full / 2 < gap_hit < full
            assert full * 5 / 18 < gap_both < full * 5 / 9


def test_front_clock_and_gap_receipt():
    data, sites, times = f.route()
    assert data["manifest"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    assert (
        sites[445:454]
        == json.loads((f.HERE / "packed_release.json").read_text())["guide"]["holders"][
            1:10
        ]
    )
    saved = json.loads(f.OUT.read_text())
    assert f.receipt() == saved
    for launch in saved["launches"]:
        x = launch["start"]
        readings = launch["readings"]
        word = np.zeros(456, int)
        word[x : x + 9] = 1
        # Every permitted move towards the receiver, checked against all stops.
        thresholds = {a["count"]: x - a["d"] for a in readings}
        for t in range(1, max(thresholds) + 1):
            j = thresholds.get(t)
            if j is not None:
                assert sum(word[: j + 1]) < 4
            for i, visit in enumerate(times):
                if visit == (t - 1) % 7 + 1 and word[i] < word[i + 1]:
                    word[i], word[i + 1] = 1, 0
            if j is not None:
                assert sum(word[: j + 1]) == 4
        at_five = next(a for a in readings if a["d"] == 5)
        assert (at_five["count"], at_five["conditional_failure_ceiling"]) == (
            32,
            f.UNIT // 2,
        )
        assert (
            min(w for w, n in at_five["joint_floors"].values() if n == -23) > 5 * 10**11
        )
    assert (
        saved["launches"][0]["readings"][-1]["conditional_failure_ceiling"] < 140000000
    )
