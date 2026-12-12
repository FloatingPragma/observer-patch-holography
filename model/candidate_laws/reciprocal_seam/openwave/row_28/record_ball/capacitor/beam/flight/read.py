"""Exact first arrivals in two independent arms and between disjoint transponders."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acosh, ceil, cosh

import networkx as nx

from .....light_area.collective import pilot
from .. import read as beam
from . import cavity

HERE = cavity.HERE
SHA = "c3d548b52c71143e573f8ccf28792e4e1562f63a28ebf408d6eeaabc7e4e3e3f"
S, A, B, F, L = (1360100000 + i for i in (3643, 3669, 3644, 3636, 3510))
PORTS = [
    (1360100000 + i, 1360100000 + j)
    for i, j in [(3641, 3643), (4230, 4236), (3514, 3515), (3513, 3518)]
]
HOSTS = [S, 1360104236, 1360103514, 1360103518]


def add(*terms):
    out = defaultdict(Q)
    for gain, v in terms:
        for e, z in v.items():
            out[e] += gain * z
    return {e: z for e, z in out.items() if z}


def check_word(word, labels, links):
    stocks = labels.copy()
    tags = {k: k for k in labels}
    field = defaultdict(int)
    for x, y in word:
        assert (x, y) in links
        e = tuple(sorted((x, y)))
        s = 1 if x < y else -1
        term = beam.cuts.swap_term(stocks[x], stocks[y], s * field[e])
        stocks[x], stocks[y] = term.left, term.right
        tags[x], tags[y] = tags[y], tags[x]
        field[e] = s * term.flux
    assert stocks == labels and all(x == y for x, y in tags.items())
    return {e: z for e, z in field.items() if z}


def turn(col, contact, labels, links):
    assert contact in col
    g = nx.Graph(e for e in col if e != contact)
    path = nx.shortest_path(g, *contact)
    assert len(path) == len(col)
    steps = list(zip(path, path[1:]))
    word = [contact] + steps + steps[-2::-1]
    if check_word(word, labels, links) != col:
        word.reverse()
    assert check_word(word, labels, links) == col
    return word


def shape(x, y):
    return [y / 9 - x / 18, 2 * x / 9, -x / 6 - y / 9]


def arms(co, n, labels, links, launch):
    sides = pilot.signs(co)

    def taps(home):
        es = sorted(tuple(sorted((x, y))) for x, y in links if x == home)
        assert len(es) == 3 and all(len(sides[e]) == 2 for e in es)
        return es

    def at(x, v):
        return [(1 if x == e[0] else -1) * v.get(e, 0) for e in taps(x)]

    def fly(v, d):
        assert all(len(sides[e]) == 2 for e in v)
        return list(pilot.direct(co, n, v, d))

    # First two steps at a covered tap depend only on the complete columns
    # through the launch and that tap. No boundary completion enters.
    words = {
        j: turn(co[j], (1360100000 + x, 1360100000 + y), labels, links)
        for j, x, y in [
            (2, 3665, 3667),
            (3, 3637, 3639),
            (12, 3636, 3639),
            (13, 3636, 3639),
        ]
    }
    basis = [check_word(w, labels, links) for w in launch]
    assert basis == [add((-3, co[1])), add((3, co[0]))]
    trials = []
    for u, v in [*beam.LAUNCHES, (-3, 3)]:
        src = add((u, basis[0]), (v, basis[1]))
        one, two = fly(src, 2)
        assert (
            all(at(t, src) == [0] * 3 for t in (A, B, L, F)) and at(F, one) == [0] * 3
        )
        x, y = Q(v - 2 * u, 9), Q(v, 3)
        assert at(A, one) == [0, x, -x] and at(B, one) == [y, -y, 0]
        assert at(F, two) == shape(x, y)
        assert bool(u or v) == any(at(L, one)) == any(at(F, two))
        trials.append(
            dict(
                turns=[u, v],
                A1=at(A, one),
                B1=at(B, one),
                L1=at(L, one),
                F1=at(F, one),
                F2=at(F, two),
            )
        )
    masks = []
    for a, b in [(0, 0), (-1, 0), (0, -1), (-1, -1), (1, 1)]:
        # The last trial has X=Y=1. An added closed turn at count one
        # has zero added magnetic component. Superpose its free response.
        dx = add((a, co[2]), (b, co[3]))
        assert not any(at(F, dx))
        z = add((1, two), (1, fly(dx, 1)[0]))
        assert at(F, z) == shape(Q(1 + a), Q(1 + b))
        masks.append(dict(turns=[a, b], F2=at(F, z)))

    replies = []
    for j in (12, 13):
        one, two = fly(co[j], 2)
        silent = [0] * 3
        assert at(S, co[j]) == at(S, one) == silent
        assert at(S, two) == [
            Q(a, 243) for a in ((4, -5, 1) if j == 12 else (0, -3, 3))
        ]
        replies.append(
            dict(
                face=j,
                **{
                    "live_minus_blocked_S2_to_S4": [silent, at(S, one), at(S, two)],
                    "delayed_minus_blocked_S2_to_S5": [
                        silent,
                        silent,
                        at(S, one),
                        at(S, two),
                    ],
                },
            )
        )
    return dict(
        addresses={
            k: [links[k, next(x for x in e if x != k)] for e in taps(k)]
            for k in [S, A, B, L, F]
        },
        positive_turns=words,
        launches=trials,
        counterturns=masks,
        replies=replies,
    )


def quartet(co, n, labels, links):
    sides = pilot.signs(co)
    assert len(set(x for e in PORTS for x in e)) == 8
    assert all(
        x in e and e in links and len(sides[e]) == 2
        for x, e in zip(HOSTS, PORTS, strict=True)
    )

    def k(a, b):
        return -sum(
            Q(2, 3 * n[i]) * s * sides[b].get(i, 0) for i, s in sides[a].items()
        )

    first = {}
    impulses = []
    for i, e in enumerate(PORTS):
        x, y = e
        term = beam.cuts.swap_term(labels[x], labels[y])
        impulses.append(term.flux)
        src = {e: term.flux}
        one, two = pilot.direct(co, n, src, 2)
        assert all(len(sides[h]) == 2 for h in one)
        undo = beam.cuts.swap_term(term.left, term.right, one[e])
        assert (undo.left, undo.right) == (labels[x], labels[y])
        off = {e: undo.flux - one[e]}
        assert off[e] == -term.flux
        after = add((1, one), (1, off))
        later = add((1, two), (1, next(pilot.direct(co, n, off, 1))))
        for j, h in enumerate(PORTS):
            if i == j:
                continue
            assert h not in src
            read = after.get(h, 0)
            assert read == term.flux * k(e, h)
            series = [0, read]
            if not read:
                assert not any(HOSTS[j] in a for a in one)
                assert later[h] == term.flux * sum(k(e, t) * k(t, h) for t in sides)
                series.append(later[h])
            assert abs(series[-1]) > Q(11, 1053)
            first[i, j] = series
    assert impulses == [-4, -4, -4, 4]
    record = []
    for (i, j), out in first.items():
        back = first[j, i]
        d = len(out) - 1
        assert d == len(back) - 1 == (2 if {i, j} == {0, 3} else 1)
        assert out[-1] / Q(impulses[i]) == back[-1] / Q(impulses[j])
        # Same forward shot subtracted in each arm. Identical disjoint
        # stocks make the return a translate of the reverse impulse.
        live = [0] * d + back
        record.append(
            dict(
                sender=i,
                listener=j,
                out=out,
                live=live,
                late=[0] + live,
                blocked=[0] * (len(live) + 1),
            )
        )
    return dict(addresses=[links[e] for e in PORTS], impulses=impulses, records=record)


def stamp(hand, value, tolerance=Q(1, 1000)):
    hits = [k for k, m in enumerate(hand) if abs(m - value) <= tolerance]
    if len(hits) != 1:
        raise ValueError("clock record absent or ambiguous")
    return hits[0]


def clocks(co, n, labels, links, a):
    """Independently calibrate the local odd part of opposite preparations."""
    sides = pilot.signs(co)

    def complete(v, d):
        # Check support at each multiplication by K, including all faces
        # contributing to its output. The two-sided test uses symmetry.
        for _ in range(d):
            assert all(len(sides[e]) == 2 for e in v)
            v = add((1, next(pilot.direct(co, n, v, 1))), (-1, v))
        return v

    words = {
        1: a,
        12: turn(co[12], (1360103636, 1360103639), labels, links),
        20: turn(co[20], (1360103514, 1360103517), labels, links),
    }
    out = {}
    for home, tap, j, t in [
        (S, (1360103642, S), 1, 5),
        (F, (F, 1360103639), 12, 3),
        (HOSTS[1], PORTS[1], 20, 3),
        (HOSTS[2], PORTS[2], 20, 3),
        (HOSTS[3], PORTS[3], 20, 5),
    ]:
        h = check_word(words[j], labels, links)
        assert check_word(words[j][::-1], labels, links) == add((-1, h))
        # <tap,K^t h>=<K^ceil(t/2) tap,K^floor(t/2) h>
        complete(h, t // 2)
        complete({tap: 1}, t - t // 2)
        sign = 1 if tap[0] == home else -1
        hand = [sign * f.get(tap, 0) for f in [h, *pilot.direct(co, n, h, t)]]
        gap = min(abs(x - y) for i, x in enumerate(hand) for y in hand[:i])
        assert gap > Q(2, 1000)
        for i, x in enumerate(hand):
            for err in (0, Q(1, 1000), Q(-1, 1000)):
                assert stamp(hand, x + err) == i
        out[home] = dict(
            tap=links[home, next(x for x in tap if x != home)],
            word=words[j],
            hand=hand,
            minimum_gap=gap,
        )
    return out


def rounding():
    r = 10
    a, b = 0.8, 0.4
    side = r * acosh(cosh(a / r) * cosh(b / r))
    levels = [a, b, b, a]
    result = []
    for i, x in enumerate(levels):
        t = []
        for j, y in enumerate(levels):
            z = 0 if i == j else (2 * x if x == y else side)
            v = 2 * z / cosh(x / r)
            assert ceil(v) == (0 if i == j else 4 if {i, j} == {0, 3} else 2)
            t.append(round(v, 7))
        result.append(t)
    return result


def measure(full=False):
    raw = (HERE / "rows.json").read_bytes()
    assert sha256(raw).hexdigest() == SHA
    saved = json.loads(raw)
    if full:
        assert saved == cavity.mounted()
    co, n, rows, links, dist = cavity.chart(dict(saved).__getitem__)
    p, labels, _, (a, b, _) = beam.prepare(beam.cuts.source.source_data(), full)
    for j in [0, 1]:
        assert n[j] == p["corners"][19 - j]
    for x in {
        x for e in PORTS + [z for j in [2, 3, 12, 13, 20] for z in co[j]] for x in e
    }:
        if x not in labels:
            labels[x] = cavity.N.label(x, rows[x])
    return dict(
        run="level202-r7904",
        manifest="c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
        rows=len(rows),
        faces=len(dist),
        clocks=clocks(co, n, labels, links, a),
        arms=arms(co, n, labels, links, [a, b]),
        quartet=quartet(co, n, labels, links),
        rounded_control=rounding(),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    report = measure(args.full)
    text = json.dumps(report, default=str, indent=2) + "\n"
    path = HERE / "record.json"
    if args.write:
        path.write_text(text)
    assert json.loads(text) == json.loads(path.read_bytes())
    print(
        "Verified both closed launches, counterturns and replies, twelve directed transfers, rounded control."
    )


if __name__ == "__main__":
    main()
