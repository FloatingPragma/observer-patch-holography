"""Whole neutral-star transfers in two exchange windows on the balanced opening."""

import argparse
from functools import cache
from fractions import Fraction as Q
from itertools import permutations
import json
from math import factorial
from pathlib import Path

from ....row_27.catalogue_link.material.launch import read as native

HERE = Path(__file__).resolve().parent
OWNERS = (1360241223, 1360241221, 1360241220, 1360241222, 1360241266, 1360241229)
EDGES = ((0, 2), (0, 3), (0, 1), (1, 4), (1, 5))
HOME = (-3, 1, 1, 1, 0, 0)
AWAY = (1, -3, 0, 0, 1, 1)
WORDS = sorted(set(permutations(HOME)))
SCALE = 10**24


def swap(word, i, j):
    x = list(word)
    x[i], x[j] = x[j], x[i]
    return tuple(x)


def flux(w):
    a, b, c, d, e, f = w
    assert sum(w) == 0
    return -c, -d, a + c + d, -e, -f


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def panel(full=False):
    src = native.price.run(full)
    item = src["cases"][1]
    assert item["trials"][1]["field_change_if_moved"] == ["0", "0"]
    db = json.loads((native.price.HERE / "sample.json").read_bytes())[1]
    base, degree, dist, _ = native.routes(db, item)
    assert [dist[k] for k in OWNERS[:4]] == [4, 5, 3, 5]
    assert not any(k in dist for k in OWNERS[4:])
    assert all(not base.get(k, 0) for k in OWNERS)
    assert [degree[k] for k in OWNERS[:2]] == [3, 3]
    d, p, *_ = list(native.r.panels())[1]
    assert d["formed"] == item["partners"]
    src = [3 * int([t[0], t[3]] == d["formed"]) for t in p["taps"]]
    assert sum(src) == 3
    first = native.r.send.step(p, src)
    field = [
        a + b - c
        for a, b, c in zip(first, native.r.send.step(p, first), src, strict=True)
    ]
    contacts = []
    incident = []
    for i, j in EDGES:
        x, y = OWNERS[i], OWNERS[j]
        (k,) = [n for n, t in enumerate(p["taps"]) if {t[0], t[3]} == {x, y}]
        t = p["taps"][k]
        assert first[k] == 0
        contacts.append(t[:6])
        incident.append(field[k] if x == t[0] else -field[k])
    assert incident == [Q(i, 513) for i in [1, 0, -1, -1, 0]]
    return dict(
        release=native.r.m.RELEASE,
        run=native.r.m.RUN,
        manifest_sha256=native.r.m.PIN,
        source=d["formed"],
        owners=list(OWNERS),
        hops=[4, 5, 3, 5, 6, 6],
        contacts=contacts,
        incident=[str(i) for i in incident],
    ), incident


@cache
def column(start, exposure):
    # Integer Horner recurrence for sum (-i t H/2)^k/k!, H=sum(I-S).
    neighbours = [[WORDS.index(swap(w, *e)) for e in EDGES] for w in WORDS]
    assert 0 <= exposure <= 4 and 20**121 * SCALE < factorial(121)
    ini = [int(w == start) for w in WORDS]
    a, b, D = ini, [0] * len(ini), 1

    def apply(z):
        return [
            exposure * (5 * x - sum(z[k] for k in ns))
            for x, ns in zip(z, neighbours, strict=True)
        ]

    for k in range(120, 0, -1):
        D *= 2 * k
        a, b = (
            [x + D * i for x, i in zip(apply(b), ini, strict=True)],
            [-x for x in apply(a)],
        )
    return [(x * SCALE // D, y * SCALE // D) for x, y in zip(a, b, strict=True)]


def phase(z):
    assert abs(z) <= 1 and SCALE < factorial(31)
    a, b = Q(1), Q(0)
    for k in range(30, 0, -1):
        a, b = 1 + z * b / k, -z * a / k
    return int(a * SCALE), int(b * SCALE)


def multiply(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def rounded(pair, den):
    # Include truncation and roundoff with a margin of one part in 10^-12.
    return [pair[0] * 10**12 // den - 1, -((-pair[1] * 10**12) // den) + 1]


def overlap(a, b):
    x, y = a
    u, v = b
    return x * u + y * v, y * u - x * v


def compare(t, s, incident):
    left = column(HOME, t)
    right = [column(w, s) for w in WORDS]
    a, b = [], []
    for w, x in zip(WORDS, left, strict=True):
        f = flux(w)
        p = Q(dot(f, f), 108)
        a.append(multiply(x, phase(p)))
        b.append(multiply(x, phase(p + dot(f, incident) / 54)))
    # Four times the change from the initial mean range, including all exits.
    scores = [
        sum(h for h, z in zip((4, 5, 3, 5, 6, 6), w, strict=True) if z) - 17
        for w in WORDS
    ]
    assert min(scores) >= -4 and max(scores) <= 8
    readings = [[0, 0] for _ in range(4)]
    x, y = flux(HOME), flux(AWAY)
    assert dot(x, y) == -1 and dot(x, x) == dot(y, y) == 3
    for i in range(len(a)):
        for j in range(i + 1):
            d = [g - h for g, h in zip(flux(WORDS[i]), flux(WORDS[j]), strict=True)]
            g, h = dot(x, d), dot(y, d)
            n = 8 * dot(d, d) - 3 * g * g - 2 * g * h - 3 * h * h
            assert 0 <= n <= 1440
            terms = [overlap(row[i], row[j]) for row in right]
            pickup = terms[WORDS.index(AWAY)]
            mean = tuple(dot(vec, scores) for vec in zip(*terms, strict=True))
            for idx, weight in enumerate([pickup, mean]):
                old = multiply(overlap(a[i], a[j]), weight)[0]
                new = multiply(overlap(b[i], b[j]), weight)[0]
                for k, val in enumerate((old, new - old)):
                    cost = val * (1 if i == j else 2)
                    pair = readings[2 * idx + k]
                    pair[0] += min(cost * 1440, cost * (1440 - n))
                    pair[1] += max(cost * 1440, cost * (1440 - n))
    keys = ("parked_transfer", "change_transfer", "parked_spread", "change_spread")
    return dict(
        exposures=[t, s],
        **{
            k: rounded(pair, (1440 << j) * SCALE**6)
            for j, (k, pair) in enumerate(zip(keys, readings, strict=True))
        },
    )


def run(full=False):
    data, incident = panel(full)
    data["unit"] = "1/1000000000000"
    data["home_to_away"] = [
        compare(*pair, incident) for pair in [(2, 2), (1, 4), (4, 1), (3, 4), (4, 3)]
    ]
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full", action="store_true")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("assertions required")
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified the five six-owner transfers.")
    else:
        print(json.dumps(result, indent=2))
