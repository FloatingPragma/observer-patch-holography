"""A paid single-file release. Only a vacancy and its neighbour exchange."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q
from ....reciprocal_seam.openwave.row_14.camera_release import measure as camera
from ....reciprocal_seam.openwave.row_14.return_threshold.read import enroll
from ...source import MANIFEST
from ..work.rule import exchange


def source(mounted=False):
    chart = enroll(MANIFEST.parent.parent / "level202-r7904" if mounted else None)
    assert (
        chart["enrollment_sha256"]
        == "ceadc65ccf5ecddb10b0c4d74b8270d875116f25f8c075df2a576d2b36b5467e"
    )
    raw = (camera.HERE / "record.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "65cb23cf38f6c7ad50a497b4b84a5dc16a1652e1a1bb845441c299422909d375"
    )
    receipt = json.loads(raw)
    assert chart["manifest_sha256"] == receipt["manifest_sha256"]
    return chart, receipt["layouts"]


def patterns(p):
    """Compress colours to 1 only for charge and occupancy. Keep exceptional weights."""
    words = {}
    for a, b, c, g in product(range(3), repeat=4):
        x = [1] * 9
        for j, k in enumerate((a, b, c)):
            x[3 * j + k] = 4 if ((j == g) != p) else 5
        words[tuple(x)] = (-1, 2, -1)[g] * (-1) ** (a + b + c)
    assert len(words) == 81 and sum(v * v for v in words.values()) == 162
    return words


def signed(p):
    """Expand the six colour slots of each term in the three odd pairs."""
    colour = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    assert len(colour) == 48
    out = {}
    for pattern, a in patterns(p).items():
        for labels, b in colour.items():
            c = iter(labels)
            out[tuple(next(c) if t == 1 else t for t in pattern)] = a * b
    assert len(out) == 3888 and sum(v * v for v in out.values()) == 7776
    return out


def prefix(word):
    return (0, *map(int, np.cumsum([Q[x] for x in word])))


def funds(words):
    squares = np.array([prefix(w) for w in words]) ** 2
    # At cut r there are r or r-1 stocks to the left.
    cap = np.maximum(squares[:, :-1], squares[:, 1:]).max(axis=0)
    # Common b at launch, rather than a common f²+b.
    fixed = np.maximum(0, squares[:, :-1] - squares[:, 1:]).max(axis=0)
    return tuple(map(int, cap)), tuple(map(int, fixed))


def mask(word, cap):
    """Compare both directions with the proposed local payment rule."""
    q = prefix(word)
    allowed = []
    for i, (stock, c) in enumerate(zip(word, cap, strict=True)):
        f = q[i + 1]
        assert c >= f * f
        forward = exchange(stock, 0, f, c - f * f)
        assert forward.admitted == (c >= q[i] ** 2)
        if forward.admitted:
            assert forward.term.flux == q[i] and forward.reserve == c - q[i] ** 2
            back = exchange(0, stock, q[i], forward.reserve)
            assert back.admitted and back.term.flux == f and back.reserve == c - f * f
        allowed.append(forward.admitted)
    return tuple(allowed)


def move(allowed, n):
    """Keep exact numerators in the vacancy basis. First layer touches the right end."""
    m = len(allowed)
    v = [(0, 0)] * m + [(1, 0)]
    for t in range(n):
        row = [(2 * a, 2 * b) for a, b in v]
        for i in range((m - 1 - t) % 2, m, 2):
            if allowed[i]:
                (a, b), (c, d) = v[i : i + 2]
                row[i] = (a + b + c - d, b - a + c + d)
                row[i + 1] = (a - b + c + d, a + b + d - c)
        v = row
    result = tuple(F(a * a + b * b, 4**n) for a, b in v)
    assert sum(result) == 1
    return result


def controls(p):
    words = patterns(p)
    cap, fixed = funds(words)
    under = cap[:-1] + (cap[-1] - 1,)
    blocked = F(0)
    copied = Counter()
    scores = Counter()
    for w, v in words.items():
        assert all(mask(w, cap))
        q = prefix(w)
        assert all(mask(w, tuple(b + x * x for b, x in zip(fixed, q[1:], strict=True))))
        ok = mask(w, under)
        assert all(ok[:-1])
        if not ok[-1]:
            blocked += F(v * v, 162)
        mark = tuple(x * x for x in q[1:])
        copied[mark] += F(v * v, 162)
        # Camera weighted directed neighbours. The unmarked charge-swap paths
        # correspond bijectively to permutations of the 48 signed colour terms.
        for i, j in combinations(range(9), 2):
            y = list(w)
            y[i], y[j] = y[j], y[i]
            t = tuple(y)
            if t != w and t in words:
                scores["full"] += F(1, 81)
                if tuple(x * x for x in prefix(t)[1:]) == mark:
                    scores["copy"] += F(1, 81)
    return dict(
        cap=cap,
        total=sum(cap),
        fixed=fixed,
        blocked=blocked,
        copy_overlap=sum(x * x for x in copied.values()),
        score=scores["full"],
        copied_score=scores["copy"],
    )


def detector(words):
    """Sufficient shells for all 36 booked returns after bringing the gap to seat 0."""
    charge = np.array(Q)[np.array(list(words))]
    n = charge.shape[1]
    cap = np.zeros(n, dtype=int)
    for i, j in combinations(range(n), 2):
        q = charge.copy()
        for k in [*range(i, j), *range(j - 2, i - 1, -1)]:
            q[:, [k, k + 1]] = q[:, [k + 1, k]]
            cap[k + 1] = max(cap[k + 1], max(q[:, : k + 1].sum(axis=1) ** 2))
        back = charge.copy()
        back[:, [i, j]] = back[:, [j, i]]
        assert np.array_equal(q, back)
    return tuple(map(int, np.maximum(cap, funds(words)[0])))


def small():
    """One held code across a vacancy, and two weak labels on three seats."""
    marks = []
    for label in range(1, 6):
        out = exchange(0, label, 0, 9)
        assert out.admitted and out.term.flux == Q[label]
        marks.append(out.reserve)
    copy = F(sum(v * v for v in Counter(marks).values()), 25)
    short = F(sum(exchange(0, label, 0, 8).admitted for label in range(1, 6)), 5)
    pair = [(4, 5), (5, 4)]
    cap, _ = funds(pair)
    assert all(all(mask(word, cap)) for word in pair)
    first_marks = [cap[0] - Q[word[0]] ** 2 for word in pair]
    assert first_marks == [9, 0]
    return dict(
        whole_code_after_copy=copy,
        arrival_if_short=short,
        pair_cap=cap,
        pair_positions=move((True, True), 4),
    )


def groups(p):
    words = patterns(p)
    return tuple(
        str(
            F(
                sum(v * v * sum(Q[t] for t in w[k : k + 3]) for w, v in words.items()),
                3 * 162,
            )
        )
        for k in (0, 3, 6)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    chart, layouts = source(parser.parse_args().mounted)
    print(chart["rim"], chart["leg"])
    print(small())
    for p in (0, 1):
        name = ("N", "P")[p]
        assert all(tuple(t[name]["triple_e"]) == groups(p) for t in layouts)
        print(name, len(signed(p)), groups(p), controls(p), detector(patterns(p)))
    for n in [1, 8, 9, 15]:
        y = move((True,) * 9, n)
        print(n, "translated", y[0], "stayed", y[9], "gap inside", sum(y[1:-1]))
