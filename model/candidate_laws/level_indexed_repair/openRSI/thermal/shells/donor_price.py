"""Exact matched input lotteries on archived deliveries. See DONOR_PRICE.md."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).with_name("crossing_return.py")))
L, R = LAB["L"], LAB["R"]


def panel():
    """Use the registered single-chain reader and compare both intake priorities."""
    raw = decompress(R["CROSS_FILE"].read_bytes())
    assert sha256(raw).hexdigest() == LAB["DIGEST"]
    sink, links, hand, _, loads, _, stored = R["A"]["load"]()
    assert [rev for rev, _ in stored] == [False, True]
    assert all(
        len(set(v for v in row if v != sink)) == sum(v != sink for v in row)
        for row in links.values()
    )
    assert all(u in links[v] for u, row in links.items() for v in row if v != sink)
    answers = {}
    paths = {}
    for (rev, trials), (flag, (prep, rows, _)) in zip(
        stored, json.loads(raw), strict=True
    ):
        assert rev == flag
        slots = {
            u: sorted((v for v in row if v != sink), reverse=rev)
            for u, row in links.items()
        }
        start = L["CHECK"]["A"]["start"](links, hand, loads, trials, "low", False)
        assert (
            sum(w % 8 >= 3 for w in R["A"]["words"](trials, "low", False)[3251]) == 17
        )
        advance, examine, books = LAB["readers"](links, slots, loads, start, rev)
        d, e = advance(start, R["common"](), prep)
        expected = [
            u
            for u in sorted(links)
            if L["CHECK"]["A"]["path"](links, d, e, u)[-1] == 4230
        ]
        assert [row[0] for row in rows] == expected and set(expected) & e == {4230}
        assert 4230 in loads and d[4230] == hand[4230]
        for u, step, trial in rows:
            state = advance((d, e), [[u]], [step])
            jobs, _, path = examine(state, [*prep, step], trial)
            assert jobs.keys() == (loads - e) | {4230} and jobs[4230] == 4027
            n = len(path) - 1
            assert answers.setdefault(u, n) == n and paths.setdefault(n, path) == path
        assert len(books) == 1
    assert Counter(answers.values()) == {81: 90, 89: 3, 91: 42, 3: 74}
    gaps = {}
    for tag in (81, 89, 91):
        path = paths[tag]
        a, b, c = [i for i, u in enumerate(path) if u == 3251]
        assert (path.index(2901, a + 1) > b) == (tag == 81)
        gaps[tag] = [Counter(pairwise(path[i : j + 1])) for i, j in ((a, b), (b, c))]
    first, second = gaps[91]
    assert gaps[89][1] == second
    assert first - gaps[89][0] == Counter([(3253, 3436), (3436, 3253)])
    assert gaps[81][0] < gaps[89][0] < first and gaps[81][1] < second
    return links, answers


def three(links, labels):
    """Replace selected neighbours by their three direct contacts and cancel returns."""
    centre = 3265
    assert labels[centre] == 91
    used = {centre}
    for expand, total, exception in [({3446}, 8, 89), ({3448, 3086}, 7, 81)]:
        tickets = Counter()
        assert expand <= set(links[centre])
        for u in links[centre]:
            if u in expand:
                tickets.update(links[u])
            else:
                tickets[u] += 3
        assert tickets.pop(centre) == len(expand)
        assert tickets.total() == total and used.isdisjoint(tickets)
        used.update(tickets)
        assert Counter(labels[u] for u in tickets.elements()) == {
            91: total - 1,
            exception: 1,
        }


# Active labels found in a search. Neither feasibility nor optimality relies
# on that search. The two rational systems below certify both.

LOW = (
    1338,
    1461,
    1467,
    1576,
    1721,
    1723,
    1836,
    1852,
    2116,
    2130,
    2134,
    2156,
    2265,
    2277,
    2281,
    2283,
    2444,
    2585,
    2617,
    2913,
    3094,
    3096,
    3124,
    3128,
    3452,
    3822,
    4021,
    4029,
    4224,
    4228,
    4439,
)
HIGH = (1229, 1350, 1588, 2279, 2911, 2939)


def solve(rows, rhs):
    """Sparse elimination over the rationals, with an independent final check."""
    n = len(rows)
    mat = [{**row, n: value} for row, value in zip(rows, rhs, strict=True)]
    for i in range(n):
        k = next(j for j in range(i, n) if mat[j].get(i))
        mat[i], mat[k] = mat[k], mat[i]
        d = mat[i][i]
        mat[i] = {u: F(a, d) for u, a in mat[i].items()}
        for j, row in enumerate(mat):
            if j == i or not row.get(i):
                continue
            c = row[i]
            for t, a in mat[i].items():
                row[t] = row.get(t, 0) - c * a
            mat[j] = {t: a for t, a in row.items() if a}
    x = [row.get(n, F(0)) for row in mat]
    assert all(
        sum(x[u] * a for u, a in row.items()) == b
        for row, b in zip(rows, rhs, strict=True)
    )
    return x


def certificate(links, labels):
    # Eliminate every multiplier that is forced to vanish.
    delivered = {u for u in labels if labels[u] != 3}
    body = {u for u in links if all(v in links for v in links[u])}
    fixed = set(links) - body
    queue = sorted(fixed)
    assert len(delivered) == 135 and not (fixed & delivered)
    for v in queue:
        if v not in delivered:
            unknown = [u for u in links[v] if u in body]
            if len(unknown) == 1:
                u = unknown[0]
                body.remove(u)
                fixed.add(u)
                queue.extend([u, *[w for w in links[u] if w in fixed]])
    assert len(body) == 125
    points = sorted(delivered | body | {v for u in body for v in links[u]})
    assert len(points) == 161
    idx = {u: i for i, u in enumerate(points)}
    n = len(points)
    rows = [{idx[u]: 3, **{idx[v]: -1 for v in links[u]}} for u in sorted(body)]
    rows.extend({idx[u]: 1} for u in LOW)
    rows.extend({idx[u]: 1, n: -1} for u in HIGH)
    target = [0] * len(body) + [int(labels[u] == 81) for u in LOW + HIGH]
    assert len(rows) == n + 1
    h = solve(rows, target)
    width = h[-1]
    assert all(0 <= h[idx[u]] - int(labels[u] == 81) <= width for u in delivered)
    transpose = [
        {j: row[i] for j, row in enumerate(rows) if i in row} for i in range(n + 1)
    ]
    z = solve(transpose, [0] * n + [1])
    q = dict(zip(LOW + HIGH, z[len(body) :], strict=True))
    p = {u: a for u, a in q.items() if a > 0}
    r = {u: -a for u, a in q.items() if a < 0}
    assert set(p) <= set(LOW) and set(r) <= set(HIGH)
    assert sum(p.values()) == sum(r.values()) == 1
    assert sum(q[u] for u in q if labels[u] == 81) == width
    # Replace one 91 ticket by another. The recorded outcome stays the same,
    # but a difference on this test vector disproves universal matching.
    assert labels[3448] == labels[3086] == 91 and h[idx[3448]] != h[idx[3086]]
    return p, r, width


def check():
    links, labels = panel()
    three(links, labels)
    p, r, width = certificate(links, labels)
    assert width == F(
        143103192825237926397729838203845, 162644438981130219663045923724424
    )
    assert (len(p), len(r)) == (29, 6)
    assert p.keys().isdisjoint(r) and 4230 not in p.keys() | r.keys()

    def mass(lottery, label):
        return sum(w for u, w in lottery.items() if labels[u] == label)

    assert mass(p, 89) > 0 and not mass(r, 89)
    echo = width * (F(5, 36) - F(2, 31)) + mass(p, 89) * (F(5, 36) - F(4, 35))
    assert F(65, 1000) < echo < F(66, 1000)
    # Under the additional common lag in RETURN_DIFFERENCE.md.
    change = 3 * width + mass(p, 89)
    assert change == F(
        429342951329998427618718804131157, 162644438981130219663045923724424
    )
    for arm in (p, r):
        print("Donors", len(arm), "probability of 19 first", mass(arm, 81))
    print("Maximum difference", width, "conditional echo difference", float(echo))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
