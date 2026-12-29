"""Recover matched peer tickets, two-way credits and pilot rate bounds."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from graphlib import TopologicalSorter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
U = 32676884


def book(f):
    return json.loads(gzip.decompress((HERE / f).read_bytes()))


def decode(row, roster, words):
    stamps = defaultdict(dict)
    prior = defaultdict(set)
    for home, hexes in words.items():
        h = int(home)
        c, d = row["starts"][home]
        ports, inlets = roster[home]
        seen = Counter()
        last = None
        for w in bytes.fromhex(hexes):
            o = w & 7
            assert o < 6
            if o < 3:
                ends = (h, ports[o])
                d += 1
            else:
                ends = (inlets[o - 3], h)
                c += 1
            seen[ends] += 1
            ticket = (*ends, seen[ends])
            stamps[ticket][h] = (c, d, w >> 3)
            if last:
                prior[ticket].add(last)
            else:
                prior[ticket]
            last = ticket
    for (a, b, _), data in stamps.items():
        if b is None:
            assert set(data) == {a}
        else:
            assert set(data) == {a, b} and data[a][2] == data[b][2]
    order = list(TopologicalSorter(prior).static_order())
    return stamps, prior, order


def interval(st, a, b, seq=1):
    req = a, b, seq
    ack = b, a, seq
    return (st[ack][a][0] - st[req][a][0], st[ack][b][0] - st[req][b][0])


def pilot_check(row, st, prior, order, mode):
    a, b, x, y = row["ends"]
    pa = [(x, a, i) for i in range(1, 11)]
    pb = [(y, b, i) for i in range(1, 10)]
    marks = pa + pb
    ancestor = {}
    for ticket in order:
        before = set().union(*(ancestor[p] for p in prior[ticket]))
        ancestor[ticket] = before | ({ticket} if ticket in marks else set())
    alternating = []
    for i, mark in enumerate(pb):
        assert pa[i] in ancestor[mark] and mark in ancestor[pa[i + 1]]
        alternating.extend((pa[i], mark))
        req = (a, b, i + 1)
        ack = (b, a, i + 1)

        # Strictly local book indices with distinct issue and receipt events;
        # the intervening two arrows follow matched tickets in the paid direction.
        def position(ticket, home):
            return sum(st[ticket][home][:2])

        assert position(pa[i], a) < position(req, a)
        assert position(req, b) < position(mark, b) < position(ack, b)
        assert position(ack, a) < position(pa[i + 1], a)
        r, m = interval(st, a, b, i + 1)
        assert r == 1 and m == 1 + 4 * int(i == 6 and mode == "pilot-held")
    alternating.append(pa[-1])
    assert all(k in st for k in marks)

    # Exact extension for a clock hypothesis. Marked epochs fix only 19
    # vertices of the paid causal order. Remaining vertices can be embedded
    # between those marks because the order of anchors is already forced.
    def fits(r, phase, rounds=9):
        dates = {mark: F(i) for i, mark in enumerate(pa)}
        dates.update({mark: phase + i * r for i, mark in enumerate(pb)})
        return all(
            dates[left] < dates[right]
            for left, right in zip(
                alternating[: 2 * rounds], alternating[1 : 2 * rounds + 1]
            )
        )

    assert fits(1, F(1, 2), 5) and fits(1, F(1, 2))
    assert fits(F(6, 5), F(1, 10), 5) and not fits(F(6, 5), F(1, 10))
    for r in (F(71, 80), F(89, 80)):
        gap = 8 * (r - 1)
        assert fits(r, (1 - gap) / 2)
    # Existence of phase is equivalent to 8*abs(r−1)<1.
    for r in (F(7, 8), F(9, 8)):
        lower = max(F(0), 8 * (1 - r))
        upper = min(F(1), 1 + 8 * (1 - r))
        assert lower == upper and not fits(r, lower)
    return interval(st, a, b, 7)


def main():
    tables = book("books.json.gz"), book("pilot-contrast.json.gz")
    trained = 0
    for pri, (base, extra) in enumerate(zip(*tables, strict=True)):
        assert base["priority"] == extra["priority"] == pri
        assert len(base["trials"]) == len(extra["trials"]) == 6
        for k, row in base["trials"].items():
            a, b, x, y = row["ends"]
            twin = extra["trials"][k]
            assert row["ends"] == twin["ends"]
            assert all(twin["starts"][h] == s for h, s in row["starts"].items())
            assert U in (a, b)
            answers = {}
            pair = {}
            for study, bank in ((base, row), (extra, twin)):
                for mode, words in bank["cases"].items():
                    st, prior, order = decode(bank, study["roster"], words)
                    if mode.startswith("pilot"):
                        answers[mode] = pilot_check(bank, st, prior, order, mode)
                        trained += 1
                    elif mode == "blank":
                        assert (a, b, 1) not in st and (b, a, 1) not in st
                    else:
                        assert st[(x, a, 1)][a][0] <= st[(a, b, 1)][a][0]
                        assert st[(y, b, 1)][b][0] < st[(a, b, 1)][b][0]
                        answers[mode] = interval(st, a, b)
                        pair[mode] = st
            assert answers == {
                "prompt": (1, 0),
                "held": (1, 4),
                "pilot": (1, 1),
                "pilot-prompt": (1, 1),
                "pilot-held": (1, 5),
            }
            p, h = pair["prompt"], pair["held"]
            assert set(p) == set(h)
            for u, v in ((a, b), (b, a)):
                ticket = u, v, 1
                assert p[ticket][u][1:] == h[ticket][u][1:]
                assert p[ticket][v] == h[ticket][v]
            assert p[a, b, 1] == h[a, b, 1]
    assert trained == 36
    print(
        "12 reciprocal preparations: caller 1 / mirror 0 or 4; parked request no reply."
    )
    print("36 nine-round pilot records: request/echo in round seven 1/1 or 1/5.")
    print(
        "Per direction 7/8 < pilot period ratio < 9/8, joint 8/9 < ratio < 9/8. Equal periods feasible."
    )
    print(
        "Credit bins in held reciprocal arms would require 3 τ_B ≤ 2 τ_A and 3 τ_A ≤ 2 τ_B."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
