"""P's payment history on the four-reader books. All computations are exact."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "cut_entropy.py"))["E"]
R = E["R"]
A, C = 0, 2
SITES = (33, 5, 138)
ZERO = (0,) * 6
CLASSES = tuple(product(range(2), repeat=2))  # 00, 01, 10, 11

# Score, then total old minus new score on EACH pattern in its class.
BALANCE = {
    (C, False): ({"0": 1}, (5, 3, -5, -3)),
    (C, True): ({"0": 1}, (2, 1, -2, -1)),
    (A, False): (
        {"010011": 1, "010101": 1, "110010": -1, "101010": -1},
        (-4, 6, -2, 3),
    ),
    (A, True): (
        {"00100": 1, "01001": 1, "10010": -1, "10101": 3, "11001": 2},
        (-2, 3, 0, 0),
    ),
}

# Sum of scores on each pattern. The first two scores compare 33,5 with 138.
# The last two compare only 33 with 5.
TESTS = {
    (C, 2): ({"00": 1}, [(3, 2, 0, 0)] * 2 + [(0, 0, 3, 2)]),
    (A, 8): (
        {
            "01100100": 1,
            "10010011": 1,
            "00101010": -1,
            "00110010": -1,
            "01010010": -1,
            "11001001": -1,
            "00100110": -2,
        },
        [(0, -4, 0, -3)] * 2 + [(-2, -1, -2, 0)],
    ),
    (A, 16): (
        {"0110010101001010": 1, "1010011001001100": 1, "1010101001010100": 1},
        [(1, 0, 0, 0), (0, 0, 1, 0)],
    ),
    (C, 44): (
        {
            "10100101001001010010100100101001001010010100": -1,
            "01001010010010100100101001010010010100101001": -2,
            "00100101001010010010100101001001010010010100": 1,
            "00101001001010010010100101001001010010100100": 1,
            "00100101001010010010100100101001010010010100": 2,
            "00100101001001010010100100101001010010010100": 1,
        },
        [(0, 2, 0, 0), (2, -1, 0, 0)],
    ),
}


def tours():
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    seen = Counter()
    charts = {}
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = R["replay"](row)
        assert not overlaps
        states = R["trips"](doors, words, n)
        p = len(row["sites"]) - 5
        a = row["sites"][p + 1]
        c = row["sites"][-2]
        send = row["doors"][p].index(a)
        receive = 3 + row["inlets"][p].index(a)
        book = bytes.fromhex(row["books"][p])
        pos = [i for i, v in enumerate(book) if v == send]
        hits = [book[i + 1 : j].count(receive) for i, j in zip(pos, pos[1:])]
        assert len(pos) == n and set(hits) == {0, 1}
        bits = "".join(map(str, hits))
        assert bits[26:136] == bits[81:191]
        for start in (81, 136):
            ids = range(start, start + 55)
            tour = [E["sample"](states[i], doors, w) for i in ids]
            assert len(set(tour)) == 55
            # Each class has the same monitored counts at each exterior pattern.
            for slot in range(6):
                move = tuple(int(i == slot) for i in range(6))
                dif = E["census"](tour, lambda h: weight(h, (0,) * 4, move))
                assert not any(v for k, v in dif.items() if not isinstance(k, tuple))
            for a0 in (3 - F(1, 512), F(3), 3 + F(1, 512)):
                c0 = (56 / (3 * a0 - 1) + 1) / 3
                u, v = a0 - 2, 3 * (c0 - 2) / 2
                measure = E["census"](tour, lambda h: weight(h, (1, v, u, u * v), ZERO))
                probs = E["probabilities"](measure)
                assert E["geometry"](probs) == (a0, c0) and probs["volume"] == F(3, 55)
            # The newest bit ends just before this send. No rotation or lookahead.
            table = {bits[i - 55 : i]: h for i, (h, _) in zip(ids, tour, strict=True)}
            assert len(table) == 55
            for bits55, h in table.items():
                assert len(bits55) == 55
                x, z = E["flags"](h)
                assert list(table.values()).count(h) == (8, 5, 5, 3)[2 * x + z]
            assert len(set(table.values())) == 10
            assert charts.setdefault((w, c), table) == table
            seen[w, c] += 1
    assert seen == dict.fromkeys(product((A, C), SITES), 4)
    for w in (A, C):
        assert all(charts[w, c].keys() == charts[w, 33].keys() for c in SITES)
    return charts


def weight(h, means, offsets):
    """Add two free shifts when Z=0, one when Z=1, per value of X."""
    x, z = E["flags"](h)
    a, b, c = offsets[3 * x : 3 * x + 3]
    d = h[2]
    change = (c, -c)[d] if z else {0: a, 1: b, None: -a - b}[d]
    return means[2 * x + z] + change


def distribution(table, k, means, offsets, positive):
    result = Counter()
    for bits, h in table.items():
        mass = weight(h, means, offsets)
        if positive:
            assert mass > 0
        result[bits[-k:]] += mass
    if positive:
        assert sum(result.values()) == 55
    return result


def pattern_scores(table, score, slide=False):
    (width,) = {len(z) for z in score}
    assert set(score) <= {bits[-width:] for bits in table}
    totals = Counter()
    for bits, h in table.items():
        value = score.get(bits[-width:], 0)
        if slide:
            value = score.get(bits[-width - 1 : -1], 0) - value
        totals[h] += value
    return totals


def certificate(table, score, expected, slide=False):
    totals = pattern_scores(table, score, slide)
    for h, total in totals.items():
        assert total == expected[CLASSES.index(E["flags"](h))]
    rate = sum(
        n * v * m
        for n, v, m in zip((3, 2, 3, 2), (0, -21, 16, -5), expected, strict=True)
    )
    return sum(totals.values()), rate


def swap(v):
    a, b, c, d, e, f = v
    return b, a, -c, e, d, -f


def controls(charts, means, positive=False):
    """Controls linear in the four class means, all zero at the native table."""
    i, j, u10, m = means
    g, h = i - j, u10 - m
    # Balance on one fewer bit. Negative controls in the basis check are formal.
    b = (
        32 * g + 18 * h,
        -16 * g - 9 * h,
        21 * g + 12 * h,
        -60 * g - 34 * h,
        30 * g + 17 * h,
        -42 * g - 24 * h,
    )
    t = (-4 * g - h, 2 * g + h, -3 * g, -2 * h, 0, -3 * h)
    for w, offsets in ((A, [b, swap(b), t]), (C, [ZERO] * 3)):
        for site, move in zip(SITES, offsets, strict=True):
            score, _ = BALANCE[w, site == 138]
            k = len(next(iter(score)))
            freq = distribution(charts[w, site], k, means, move, positive)
            flow = Counter()
            for word, value in freq.items():
                flow[word[:-1]] += value
                flow[word[1:]] -= value
            assert not any(flow.values())

    def match(w, k, moves, require_balance=False):
        data = [
            distribution(charts[w, c], k, means, move, positive)
            for c, move in zip(SITES[: len(moves)], moves, strict=True)
        ]
        assert all(z == data[0] for z in data)
        if require_balance:
            flow = Counter()
            for word, value in data[0].items():
                flow[word[:-1]] += value
                flow[word[1:]] -= value
            assert not any(flow.values())

    # A common balanced five-bit distribution when D attaches to A.
    b5 = (-4 * g, 2 * g, -3 * g, -4 * h, 2 * h, -3 * h)
    match(A, 5, [b5, swap(b5), t], True)
    match(C, 1, [ZERO] * 3)
    e = 4 * g + 3 * h
    f = 3 * g + F(5, 2) * h
    b7 = (e, 0, -g, -f, -6 * g - 4 * h, -g - F(3, 2) * h)
    for shift in (0, u10 - i):
        b = tuple(y + shift * z for y, z in zip(b7, (-2, 0, -4, 3, 0, 7), strict=True))
        other = (
            e - 2 * shift,
            0,
            e / 2 - shift,
            -f + 3 * shift,
            -6 * g - 4 * h,
            2 * shift,
        )
        moves = [b, swap(b), other]
        match(A, 7, moves)
        for c, off in zip(SITES, moves, strict=True):
            assert (
                sum(
                    weight(r, means, off) for r in charts[A, c].values() if r[2] is None
                )
                == 8 * i + 5 * u10 - 8 * e + 5 * (f + 6 * g + 4 * h) + shift
            )
    b15 = (0, i - u10, 0, 0, 0, 0)
    match(A, 15, [b15, swap(b15)])
    b43 = (2 * g, -4 * g, 3 * g, 2 * h, -4 * h, 3 * h)
    match(C, 43, [b43, swap(b43)])

    # Both placements also agree on eleven bits for any shared D return rate.
    for shift in (0, u10 - i):
        b11 = (shift, 0, 0, 0, 0, 0)
        t11 = (-2 * g, 0, 0, F(8, 5) * (shift + 2 * g), 0, 0)
        match(C, 11, [b11, t11])
        for c, off in ((33, b11), (5, t11)):
            assert (
                sum(
                    weight(r, means, off) for r in charts[C, c].values() if r[2] is None
                )
                == 8 * i + 5 * u10 - 8 * shift
            )


def extra_rate(charts):
    score = {"001001010010": -5, "001010010100": 8}
    c33 = pattern_scores(charts[C, 33], score)
    c5 = pattern_scores(charts[C, 5], score)
    for r in c33:
        pos = CLASSES.index(E["flags"](r))
        assert c33[r] == (8, 0, -5, -5)[pos]
        completions = (8, 5, 5, 3)[pos]
        assert c5[r] - completions * (r[2] is None) == (0, 8, -10, 0)[pos]


def main():
    charts = tours()
    print("12 main books, two tours of 55 each. All three placements per attachment.")
    for w in (A, C):
        for c in SITES:
            score, expected = BALANCE[w, c == 138]
            total, rate = certificate(charts[w, c], score, expected, True)
            assert total == 0 and rate != 0
            k = len(next(iter(score))) + 1
            all_words = ("".join(q) for q in product("01", repeat=k))
            diffs = {score.get(q[:-1], 0) - score.get(q[1:], 0) for q in all_words}
            assert max(diffs) - min(diffs) == {2: 2, 7: 4, 6: 6}[k]
            print(
                "D by",
                "ABC"[w],
                "site C",
                c,
                "first unbalanced length",
                len(next(iter(score))) + 1,
                "880 times slope",
                rate,
            )
    for (w, k), (score, patterns) in TESTS.items():
        assert all(len(z) == k for z in score)
        rows = [
            certificate(charts[w, c], score, p)
            for c, p in zip(SITES[: len(patterns)], patterns, strict=True)
        ]
        assert len(set(r[0] for r in rows)) == 1
        assert rows[0][1] != rows[-1][1]
        print("D by", "ABC"[w], "length", k, "880 times slopes", [r[1] for r in rows])
    extra_rate(charts)
    # Four basis vectors give a proof by linearity for arbitrary real means.
    for j in range(4):
        controls(charts, tuple(F(i == j) for i in range(4)))
    for a in (3 - F(1, 512), F(3), 3 + F(1, 512)):
        c = (56 / (3 * a - 1) + 1) / 3
        u, v = a - 2, 3 * (c - 2) / 2
        assert 24 + 10 * v + 15 * u + 6 * u * v == 55
        controls(charts, (F(1), v, u, u * v), True)
    print("All shorter controls pass on four basis vectors and on both sides of a=3.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
