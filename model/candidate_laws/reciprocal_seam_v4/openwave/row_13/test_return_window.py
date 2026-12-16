"""Separate cut-current enumeration and positive-colour sector replay."""

from itertools import product
import json
from math import pi, sin, hypot, prod

import numpy as np
from . import fragment_flight as native
from . import return_window as ex


def cut_words():
    # Fix spacings and translate the whole layout. The exterior contribution
    # falls seven rungs per place since the end fields are -3 and -4.
    for a in range(1, 445):
        for b in range(1, 446 - a):
            for rank, (first, second) in enumerate(((-6, -5), (-2, -5), (-2, -1))):
                price = a * first**2 + b * second**2 + (445 - a - b) * 16
                dx, rem = divmod(price - 5581, 7)
                if rem == 0 and 0 <= dx <= 445 - a - b:
                    x = 4 + dx
                    yield (
                        (x + a, x + a + b, x),
                        (x, x + a + b, x + a),
                        (x, x + a, x + a + b),
                    )[rank]


def replay(start, end, times):
    # Each cut is served once. A change in its net left charge forces a swap.
    def prefix(w, k):
        return (w[0] <= k) + (w[1] <= k) - 3 * (w[2] <= k)

    count = 0
    word = start
    for t in range(7):
        incident = {
            k for x in word for k in (x - 1, x) if 4 <= k < 449 and times[k] == t
        }
        for k in incident:
            if word[:2] == (k, k + 1):
                continue
            count += 1
            if prefix(start, k) != prefix(end, k):
                word = tuple(2 * k + 1 - x if k <= x <= k + 1 else x for x in word)
    return count if word == end else None


def test_cut_currents_recover_all_same_price_paths():
    _, times, _ = native.work_order.chart()
    times = times.tolist()
    words = set(cut_words())
    assert len(words) == 4870 and words == ex.level()
    cells = {}
    for w in words:
        cells.setdefault(tuple(x // 8 for x in w), []).append(w)
    rebuilt = {}
    for w in words:
        for cell in product(*(range(x // 8 - 1, x // 8 + 2) for x in w)):
            for v in cells.get(cell, ()):
                if all(abs(u - t) <= 7 for u, t in zip(w, v, strict=True)):
                    n = replay(w, v, times)
                    if n is not None:
                        rebuilt[w, v] = n
    assert len(rebuilt) == 6026
    assert rebuilt == {(w, v): n for w, v, n in ex.paths(words, times)}


def test_two_bank_answers_and_control():
    record = json.loads(ex.OUT.read_bytes())
    assert ex.receipt() == record
    assert record["certificate"]["norm_squared_upper_billionths"] < 92180000
    prob = {k: v / record["scale"] for k, v in record["probabilities"].items()}
    for label, ds in (
        ("CCL", (5, 15, 24)),
        ("LCC", (27, 9, 32)),
        ("separated", (5, 3, 15, 15)),
    ):
        g = pi / 4
        w = [hypot(g, d / 216) for d in ds]
        assert abs(prob[label] - prod(1 - (g * sin(r) / r) ** 2 for r in w)) < 1e-12
    p, q, c = prob["hit14"], prob["both14_21"], prob["touching_hit14"]
    assert 0.125769 * c <= q <= 0.126712 * c + 0.09218 * (p - c)
    e = 1e-5
    assert (q - e - 0.09218 * (p + e)) / (0.126712 - 0.09218) > 0.00043
    assert p - e - (q + e) / 0.125769 > 0.00060
    assert 0.125769 > prob["separated"] and prob["separated"] < 0.09218
    assert (1 + 0.09218**0.5) / 2 < 0.652 and (1 + 0.126712**0.5) / 2 < 0.678

    def fraction(s, t):
        a = max(0, (s * t) ** 0.5 - ((1 - s) * (1 - t)) ** 0.5)
        return max(0, (a * a - 0.09218) / (0.126712 - 0.09218))

    s, t = 1 - e, prob["CCL"] - e
    assert s * fraction(s, t) > 0.91 and t * fraction(s, t) > 0.114
    assert fraction(1, prob["separated"]) == fraction(p, prob["unread14_hit21"]) == 0


def test_bank_control_with_independent_colour_sectors():
    prob = json.loads(ex.OUT.read_bytes())["probabilities"]
    _, times, _ = native.work_order.chart()
    places, rungs, phase, layers = native.prepare(204, 242, times)
    launch = np.flatnonzero(np.all(places == (220, 221, 222), axis=1))[-1]
    z = np.zeros((len(places), 6), complex)
    z[launch, [2, 5]] = 1
    level = rungs == rungs[launch]
    compact = (places[:, 2] - places[:, 0]) == 2

    def check(x, name, mask):
        # The ordered launch splits equally between the two signs.
        assert abs((abs(x[mask]) ** 2).sum() / 2 - prob[name] / 10**12) < 1e-12

    for t in range(14):
        layer = layers[t % 7]
        for edge in layer[2]:
            assert not z[edge].any()
        native.visit(z, phase, layer)
    check(z, "hit14", level)
    check(z, "touching_hit14", level & compact)
    marked = z.copy()
    marked[~level] = 0
    for layer in layers:
        for edge in layer[2]:
            assert not z[edge].any() and not marked[edge].any()
        native.visit(z, phase, layer)
        native.visit(marked, phase, layer)
    check(z, "unread14_hit21", level)
    check(marked, "both14_21", level)
