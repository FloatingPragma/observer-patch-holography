"""Exact one-station discrimination on the matched NESTED_GAPS orders."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path

X, Y = "ABBBAAABBBAA", "BBAAABBBAAAB"


def records(path):
    raw = decompress(path.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "443ae1af6c36129dc0b34fb2245530281a9866e26d808a70252b60c70f3df1b6"
    )
    same = None
    for rev, ((prefix, trials), _) in json.loads(raw):
        groups = {}
        for home, route, words, packets in trials:
            positions = [
                [i for i, v in enumerate(route) if v == u] for u in (5170, 4720)
            ]
            for idx, row in enumerate(positions):
                assert len(row) == len(packets[idx]) == 6
                assert [route[i - 1] for i in row] == [p[0] for p in packets[idx]]
            order = "".join(
                "A" if u == 5170 else "B" for u in route if u in (5170, 4720)
            )
            assert order in (X, Y)
            a, b = positions if order == X else positions[::-1]
            # For Y swap the observers and reverse the whole chain.
            if order == Y:
                a, b = [-i for i in reversed(a)], [-i for i in reversed(b)]
            assert a[0] < b[0] < b[2] < a[1] < a[3] < b[3] < b[5] < a[4]
            key = json.dumps([prefix[:2], words[:2], packets[:2]])
            groups.setdefault(key, {})[home] = order
        assert sorted(map(len, groups.values())) == [4, 5, 19]
        match = max(groups.values(), key=len)
        assert Counter(match.values()) == {X: 5, Y: 14}
        assert same in (None, match)
        same = match
        print(
            "Reversed priority", rev, "identical endpoint words and packets", len(match)
        )


def m(z, c):
    return max(1, z) / c


def h(z, c):
    return z / (1 + m(z, c))


def k(z, c):
    return z + m(z, c)


def cuts(c):
    out = [1 / c]
    while (p := k(out[-1], c)) < h(c, c):
        z = p * (1 + 1 / c) if p <= h(Q(1), c) else c * p / (c - p)
        assert z > out[-1] and h(z, c) == p and z < c
        out.append(z)
    return out


def levels(d, c):
    # Choose strictly separated representatives, one in each bin.
    z = [c]
    for lower in reversed(d[1:-1]):
        p = h(z[-1], c)
        upper = p - 1 / c if p <= k(Q(1), c) else p * c / (c + 1)
        assert lower < upper and k(upper, c) == p
        scale = 1 << int(2 / (upper - lower)).bit_length()
        z.append(Q(int(lower * scale) + 1, scale))
    z.append(d[0])
    z.reverse()
    assert [sum(x > b for b in d[1:]) for x in z] == list(range(len(d)))
    return z


def witness(c, u, v, word):
    a = (u, m(u, c), Q(1), u, m(u, c))
    b = (m(v, c), v, Q(1), m(v, c), v)
    assert all(max(w) / min(w) <= c for w in (a, b))
    r = (1 + v + m(v, c)) / (1 + u + m(u, c))
    high, low = (u, v) if word == X else (v, u)
    assert high / low > (c / (c - 1)) ** 2
    if word == X:
        assert h(u, c) > k(v, c)
        gap = r * u - v - m(v, c)
        assert gap == 1 - r * (1 + m(u, c)) > 0
        first_a, first_b = Q(0), gap / 2
    else:
        assert h(v, c) > k(u, c)
        gap = v - r * (u + m(u, c))
        assert gap == r - 1 - m(v, c) > 0
        first_a, first_b = gap / 2, -m(v, c)
    dates = [(first_a + r * t, "A") for t in accumulate(a, initial=0)]
    dates.extend((first_b + t, "B") for t in accumulate(b, initial=0))
    assert len({t for t, _ in dates}) == 12
    assert "".join(w for _, w in sorted(dates)) == word
    s = (a[0] + a[3]) / (a[0] + a[2] + a[3])
    t = (b[1] + b[4]) / (b[1] + b[2] + b[4])
    assert s > t if word == X else s < t
    return a, b


def check(c, expected):
    d = cuts(c)
    n = len(d) - 1
    assert n == expected
    if not n:
        assert c <= 2
        return
    limit = c / (c - 1)
    assert h(limit, c) == k(1 / limit, c) == 1
    above = min(c, limit + Q(1, 10**6))
    witness(c, above, 1 / above, X)
    witness(c, 1 / above, above, Y)
    z = levels(d, c)
    sample = {X: [], Y: []}
    for lo, hi in zip(z, z[1:]):
        sample[X].append(witness(c, hi, lo, X))
        sample[Y].append(witness(c, lo, hi, Y))
    for station in (0, 1):
        cx, cy = (Counter(pair[station] for pair in sample[word]) for word in (X, Y))
        assert sum((cx - cy).values()) == sum((cy - cx).values()) == 1
    print("Contrast", c, "cuts", n, "optimal single-vote success", Q(n + 1, 2 * n))


def main():
    records(Path(__file__).with_name("nested_gaps.json.gz"))
    for c, n in [
        (2, 0),
        (Q(2732, 1000), 1),
        (Q(2733, 1000), 2),
        (3, 2),
        (4, 3),
        (5, 4),
        (6, 6),
        (10, 11),
        (100, 136),
    ]:
        check(Q(c), n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
