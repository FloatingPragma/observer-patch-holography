"""Single live echo. A private two-link follow-up provides the balanced flag."""

import json
from fractions import Fraction as F
from itertools import product
from math import log

import numpy as np

from ..echoport import echo
from ..ports import channel
from ..sky import balls, report, sky

U, C, A = report.U, report.C, channel.A
TRIPLE = (U, C, A)
WORDS = ("01011101", "01010001")
SINGLE = ("0100011010", "0100010010")
# D B A C H J. Swap the pair on either side of AC with AC itself.
FROM_DB = (1, 0, 2, 1)
FROM_HJ = (3, 2, 4, 3)


def integer(word):
    a = [1, 0, 0]
    for j in map(int, word):
        x, y = a[j : j + 2]
        a = [2 * z for z in a]
        a[j], a[j + 1] = x + y - 1j * (x - y), x + y + 1j * (x - y)
    return [F(int(z.real) ** 2 + int(z.imag) ** 2, 4 ** len(word)) for z in a]


def shortest():
    answers = [F(23, 64), F(55, 64)]
    first = {}
    for n in range(11):
        sets = [[], []]
        for chars in product("01", repeat=n):
            w = "".join(chars)
            h = 1 - integer(w)[1]
            if h in answers:
                first.setdefault(h, n)
                sets[answers.index(h)].append(w)
        if all(sets):
            distance = min(
                sum(i != j for i, j in zip(a, b, strict=True))
                for a, b in product(*sets)
            )
            assert distance == (1 if n == 10 else 2)
    assert sorted(first.values()) == [8, 8]


def triple(w):
    state = channel.ket([1, 0, 0])
    marked = np.array([1.0, 0.0, 0.0])
    for i in map(int, w):
        state = channel.apply(state, (i, i + 1), 1)
        marked[i] = marked[i + 1] = (marked[i] + marked[i + 1]) / 2
    p = integer(w)
    assert (
        np.max(
            abs(
                np.array([channel.position(state, i) for i in range(3)])
                - np.array(p, float)
            )
        )
        < 1e-12
    )
    for i in range(3):
        x = channel.ket([int(j == i) for j in range(3)])
        for k in range(i, 0, -1):
            x = channel.apply(x, (k - 1, k))
        assert channel.position(x, 0) > 1 - 1e-12
    return 1 - p[1], 1 - marked[1]


def block(v, word):
    z = sky.product(tuple(i for i in word for _ in range(2))) @ v
    return z


def read(v):
    """On a sharp terminal copy, read AC alone and park the single off AC."""
    p = abs(v) ** 2
    assert max(p) > 1 - 1e-12
    return (round(float(p[2])), round(float(p[3])))


def regional(pos, outside):
    """The private pre-message flag is known to AC. No access to the launch letter."""
    v = sky.ROOT[:, pos]
    first = read(v)
    v = block(v, FROM_DB)
    second = read(v)
    hit = sum(second)
    if hit:
        assert outside
        letter = second[1]
        v = block(v, FROM_DB)
    elif outside:
        letter = sum(first)
    else:
        v = block(v, FROM_HJ)
        third = read(v)
        assert sum(third) == 1
        letter = third[1]
        v = block(v, FROM_HJ)
    assert read(v) == (0, 0)
    return hit, letter


def joint(word, q, flag):
    _, yes, no, _ = echo.trial(word)
    out = np.zeros((2, 2, 2))
    fair = abs(channel.pulse(0, 1)[[2, 1], 2]) ** 2
    for outside, weight, hist in [(True, q, yes), (False, 1 - q, no)]:
        for origin in range(2):
            for pos, mass in enumerate(hist[:, origin]):
                if mass < 1e-14:
                    continue
                hit, label = regional(pos, outside)
                assert label == origin and hit == int(pos < 2)
                h = float(flag[hit])
                for tag, p in enumerate((1 - h, h)):
                    out[tag, label] += weight / 2 * mass * p * fair
    assert abs(out.sum() - 1) < 1e-12
    return out


def run():
    rec = channel.registration()
    assert rec["rank_field"][f"{U}-{C}"] == (3, 0)
    assert rec["rank_field"][f"{C}-{A}"] == (31, 0)
    start = report.ready((1, 1))
    assert all(report.ready(c) == start for c in product((1, 2, 3), repeat=2))
    table = [
        report.send(s)
        for s in [(0, 0, 0), *[(1, b, c) for b, c in product((0, 1), repeat=2)]]
    ]
    assert len(set(table)) == 5
    h, m = zip(*(triple(w) for w in WORDS), strict=True)
    assert h == (F(23, 64), F(55, 64)) and m == (43 / 64, 43 / 64)
    assert tuple(triple(w)[0] for w in SINGLE) == h
    shortest()
    data = []
    for word in balls.WORDS:
        r = float(echo.exact(word)[0])
        q = balls.matched(r)
        t = q * r * r
        actual = joint(word, q, h)
        flag = sum(actual[1].flat)
        expected = (1 + t - 9 / 32) / 2
        assert abs(flag - expected) < 1e-12
        five = np.r_[flag, actual[0].ravel()]
        prior, banks = report.report(word, q)
        assert np.max(abs(five - prior)) < 1e-12
        assert np.max(abs(actual - banks.sum(axis=0))) < 1e-12
        assert abs(joint(word, q, m)[1].sum() - 43 / 64) < 1e-12
        data.append({"word": word, "q": q, "live": t, "receiver": five.tolist()})

    def entropy(p):
        return -p * log(p) - (1 - p) * log(1 - p)

    surrender = log(23 / 9) + entropy(55 / 64) - entropy(23 / 64)
    return {
        "manifest": rec["manifest"],
        "private_reader": TRIPLE,
        "receiver": report.R,
        "ready_probability": float(np.prod([row[-1] for row in start])),
        "words": WORDS,
        "words_one_switch": SINGLE,
        "vacancy": [str(x) for x in h],
        "marked": m,
        "visible_hit_residual": surrender,
        "reports": data,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
