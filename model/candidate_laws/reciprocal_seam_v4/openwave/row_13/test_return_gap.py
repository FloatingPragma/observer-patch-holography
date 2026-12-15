"""Validate the small return contrast by an independent interval path sum."""

from functools import lru_cache
import json

from flint import acb, acb_mat, arb, ctx
import numpy as np
import pytest

from . import return_gap as m

DATA = json.loads(m.OUT.read_bytes())


def certified(side, slots):
    # Direct ordered charges. Keep the neutral upper distinct from a vacancy.
    empty = 9
    weak = -3 if side == "N" else 0
    e = -2 - weak
    g = arb.pi() / 4
    first, last = 347, 363
    order = slots[first:last]

    @lru_cache(None)
    def phase(units):
        return acb(0, -arb(units) / 108).exp()

    @lru_cache(None)
    def step(x, y):
        # Exact two-word exponential, including its active cut in this factor.
        d = arb(y - x) / 216
        w = (g * g + d * d).sqrt()
        scale = acb(0, -g - arb(x + y) / 216).exp()
        return scale * acb(w.cos(), d * w.sin() / w), scale * acb(0, g * w.sin() / w)

    def field(word, k):
        return e + sum(x for x in word[: k + 1] if x != empty)

    def apply(state, t):
        out = {}
        for word, v in state.items():
            assert word[0] == word[-1] == empty
            cost = sum(field(word, k) ** 2 for k, j in enumerate(order) if j != t)
            out[word] = [a * phase(cost) for a in v]
        for k in np.flatnonzero(order == t).tolist():
            moved = {}
            for word, v in out.items():
                x = field(word, k) ** 2
                if word[k] == word[k + 1]:
                    moved[word] = [a * phase(x) for a in v]
                else:
                    z = word[:k] + (word[k + 1], word[k]) + word[k + 2 :]
                    stay, go = step(x, field(z, k) ** 2)
                    for target, c in ((word, stay), (z, go)):
                        row = moved.setdefault(target, [acb(0)] * 3)
                        for j in range(3):
                            row[j] = row[j] + c * v[j]
            out = moved
        return out

    def gram(state):
        a = acb_mat(list(state.values()))
        return a.conjugate().transpose() * a

    state = {}
    for i in range(3):
        w = [empty] * (last - first + 1)
        w[353 - first : 356 - first] = [1, 1, 1]
        w[353 - first + i] = weak
        state[tuple(w)] = [acb(int(i == j)) for j in range(3)]
    for cycle in range(3):
        for t in range(1, 8):
            state = apply(state, t)
        if cycle == 0:
            state = {
                w: v
                for w, v in state.items()
                if w[351 - first] != empty and w[357 - first] != empty
            }
            span = gram(state)
        else:
            home = {
                w: v
                for w, v in state.items()
                if empty not in w[353 - first : 356 - first]
            }
            if cycle == 1:
                assert not home
    return span, gram(home)


@pytest.mark.parametrize("side", "NP")
def test_causal_return(side):
    _, slots = m.g.m.d.launch.n.chart()
    with ctx.workdps(42):
        s, r = certified(side, slots)
        pivot = arb(90403 if side == "N" else 90407) / 10**8
        margin = (s * pivot - r) * (1 if side == "N" else -1)
        for k in range(1, 4):
            sub = acb_mat([[margin[i, j] for j in range(k)] for i in range(k)])
            assert sub.det().real > 0
        span, tip, stops = m.forms(side, slots)
        for exact, y in ((s, span), (r, stops[1][1]["span_then_home"])):
            for i in range(3):
                for j in range(3):
                    assert abs(exact[i, j] - complex(y[i, j])) < 1e-13
    assert np.allclose(m.g.outward(side)[1], tip, atol=1e-13, rtol=0)
    if side == "N":
        assert np.linalg.eigvalsh(stops[0][1]["copy_debit"])[-1] < -0.00022
        assert np.linalg.eigvalsh(stops[-1][1]["copy_debit"])[0] > 0.00010


def effect(pilots):
    a, b, x, y = np.asarray(pilots) / m.g.SCALE
    z = x - (a + b) / 2 + 1j * ((a + b) / 2 - y)
    return np.array([[a, z], [z.conjugate(), b]])


def test_saved_pilots_and_aperture():
    earlier = json.loads(m.g.OUT.read_bytes())
    _, slots = m.g.m.d.launch.n.chart()
    # The large occupation guard separates the two sides throughout.
    for a, b, expected in (
        (56, 66, (38, 81)),
        (152, 162, (139, 178)),
        (345, 355, (329, 371)),
        (440, 451, (421, 455)),
        (353, 355, (338, 371)),
    ):
        for t in range(56):
            a -= int(a > 0 and slots[a - 1] == t % 7 + 1)
            b += int(b < 455 and slots[b] == t % 7 + 1)
        assert (a, b) == expected
    fresh = m.report()
    assert fresh["manifest"] == DATA["manifest"] == earlier["manifest"]
    for side in "NP":
        old = DATA[side]
        for key, ref in (("span", "both_extremes"), ("tip", "weak_at_357")):
            np.testing.assert_allclose(old[key], fresh[side][key], rtol=0, atol=4)
            np.testing.assert_allclose(old[key][0], earlier[side][ref], rtol=0, atol=4)
        copied = earlier[side]["weak_at_357_after_copy"]
        np.testing.assert_allclose(np.mean(old["tip"], axis=0), copied, rtol=0, atol=2)
        for i, (row, new) in enumerate(
            zip(old["returns"], fresh[side]["returns"], strict=True)
        ):
            assert row["stop"] == new["stop"] == 28 + i * 7
            for key in ("span_then_home", "copy_home", "free_home", "copy_debit"):
                np.testing.assert_allclose(row[key], new[key], rtol=0, atol=4)
            for j in range(2):
                if i:
                    assert (
                        np.linalg.eigvalsh(effect(row["span_then_home"][j]))[0] > 1.7e-7
                    )
                else:
                    assert row["span_then_home"][j] == [0] * 4
                if row["stop"] == 35:
                    d = effect(row["copy_home"][j]) - effect(row["free_home"][j])
                    if side == "N":
                        assert np.linalg.eigvalsh(d)[-1] < -7.8e-5
                    else:
                        assert np.linalg.eigvalsh(d)[0] > 1.64e-5
                if side == "N":
                    w = np.linalg.eigvalsh(effect(row["copy_debit"][j]))
                    if i == 0:
                        assert w[-1] < -3.7e-5
                    if i == 6:
                        assert w[0] > 0.00059
