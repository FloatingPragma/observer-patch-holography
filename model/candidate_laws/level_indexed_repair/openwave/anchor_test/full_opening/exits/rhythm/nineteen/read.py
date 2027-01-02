"""Read worker 19 alone for the job. Audit every signed byte separately."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[5] / "openRSI/thermal/shells"
SITES = (3, 10, 8, 23)
PREPS = ((520, 520, 0, 0), (0, 0, 182, 858))
DOORS = {
    19: (0, 0, 8),
    8: (19, 21, 3),
    21: (0, 38, 8),
    38: (23, 21, 0),
    23: (40, 10, 38),
    10: (23, 0, 3),
    3: (8, 10, 0),
    40: (0, 0, 23),
}
HAND = [1, 0, 0, 2, 0, 2, 2, 2]


def read(path, expected):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == expected
    return json.loads(raw)


def job(word):
    issues = [i for i, b in enumerate(word) if b < 3]
    assert len(issues) >= 6
    return issues[2] - issues[0] == issues[5] - issues[3] == 2


def replay(flip, initial, prep, offers, stops, books, reports, after_issue=False):
    stock = Counter(dict(zip(SITES, prep, strict=True)))
    hand = dict(zip(DOORS, HAND, strict=True))
    src = {
        u: sorted((v for v, row in DOORS.items() if u in row), reverse=flip)
        for u in DOORS
    }
    if initial is None:
        assert reports is None
        initial = [[0, 0]] * len(DOORS)  # No reports are read in a prefix test.
    known = {u: pair[:] for u, pair in zip(DOORS, initial, strict=True)}
    page = {u: bytearray() for u in DOORS}
    marks = [[], []]
    lane = 1
    k = 0

    def words():
        return [w.hex() for w in page.values()]

    while sum(stock.values()):
        incoming = {u: set() for u in DOORS}
        for u, row in DOORS.items():
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u])):
                stock[u] -= 1
                d = hand[u]
                page[u].append(d)
                hand[u] = (d + 1) % 3
                if v := row[d]:
                    assert v % 2 != lane and u not in incoming[v]
                    incoming[v].add(u)
        lane = 1 - lane
        for v in DOORS:
            for j, u in enumerate(src[v]):
                if u not in incoming[v]:
                    continue
                page[v].append(3 + j)
                stock[v] += 1
                known[v] = list(map(max, known[v], known[u]))
                if v in (19, 40):
                    i = int(v == 40)
                    marks[i].append(known[v][1 - i])
                    known[v][i] += 1
        ready = page[19] == bytes([3, 1]) if after_issue else bool(incoming[19])
        if ready and k < len(offers):
            assert len(marks[0]) == k + 1 and words() == stops[k]
            stock[19] += offers[k]
            k += 1
        if reports is None and offers:
            n = len(page[19])
            done = n >= 3 if after_issue else n - len(marks[0]) >= 6
            if done:
                break
    assert k == len(offers) == len(stops)
    assert words() == books and (reports is None or marks == reports)
    if offers and sum(offers) == 0:
        assert list(hand.values()) == HAND
    return bytes(page[19])


def check():
    archive = read(
        HERE / "books.json.gz",
        "2347019165cb0527784ab25ae3474a55bd93eae94e2c95affab24a0ec6418987",
    )
    split = read(
        HERE / "split.json.gz",
        "b38c1d1ef300bc7c3d9fb17db39deba8dfd2431b863f6a5f95aac2da5516bf29",
    )
    original = read(
        SHELLS / "crossed.json.gz",
        "3bc46532235b6ec3464a7c52d27ac97a2db0a17d1556c23a45b839df63abd265",
    )
    later = read(
        HERE / "later.json.gz",
        "0a8fb925b284c8fbd135d395d870cf1e8a44feb1bbc24edee58bc2b273265072",
    )
    for flip, (key, rows), (k2, (known, hand, *extra)), (k3, start, baseline), (
        k4,
        shifted,
    ) in zip((False, True), archive, split, original, later, strict=True):
        assert key == k2 == k3 == k4 == [flip, 0, 0, 0, 113, 118]
        assert hand == HAND and start == [121, 122] == [known[0][0], known[-1][1]]
        pair = ((536, 424, 0, 80), (532, 428, 1, 79))
        group = read(
            HERE / "matched.json.gz",
            "2e071a96bf1a07aa3ff7d43a97f8dde6e62ea9cbce71852733f4b5e90b03271a",
        )
        k5, controls = group[int(flip)]
        assert k5 == key
        for (g, n, cut, books, marks), (p, bid) in zip(
            controls, product(pair, (*range(6), "split", "later")), strict=True
        ):
            assert tuple(g) == p and n == bid
            if n == "split":
                w = replay(flip, known, p, [2, 2], cut, books, marks)
                assert job(w)
            elif n == "later":
                w = replay(flip, known, p, [1], [cut], books, marks, after_issue=True)
                assert w[:3] == bytes([3, 1, 2])
            else:
                w = replay(flip, known, p, [n], [cut], books, marks)
                assert job(w) == (n >= 5 - pair.index(p))
                if n == 0:
                    assert list(map(len, marks)) == [156, 180]
        panel = {}
        for (g, n, cut, books, marks), (p, bid) in zip(
            rows, product(PREPS, range(6)), strict=True
        ):
            assert tuple(g) == p and n == bid
            w = replay(flip, known, p, [n], [cut], books, marks)
            panel[p, n] = w
            if n == 0:
                assert [g, books, marks] in baseline
                assert list(map(len, marks)) == [156, 156 if p == PREPS[0] else 468]
                assert marks[0][:2] == ([121, 123] if p == PREPS[0] else [121, 121])
        first, second = PREPS
        accepted = [[n for n in range(6) if job(panel[p, n])] for p in PREPS]
        assert accepted == [[5], [4, 5]]
        for n in range(6):
            a, b = panel[first, n], panel[second, n]
            assert (a == b) == (n < 3)
            if n >= 3:
                assert a[:5] == bytes([3, 1, 2, 0, 1]) and b[:5] == bytes(
                    [3, 1, 2, 0, 3]
                )
        answers = []
        for p, (g, offers, cuts, books, marks) in zip(PREPS, extra, strict=True):
            assert tuple(g) == p and offers == [2, 2]
            w = replay(flip, known, p, offers, cuts, books, marks)
            assert job(w) and w[:8] == bytes([3, 1, 2, 0] * 2)
            answers.append(w)
        assert answers[0] == answers[1]
        for p, (g, n, cut, books, marks) in zip(PREPS, shifted, strict=True):
            assert tuple(g) == p and n == 1
            w = replay(flip, known, p, [n], [cut], books, marks, after_issue=True)
            assert w[:3] == bytes([3, 1, 2 if p == first else 3])
        print(
            "Reverse priority",
            flip,
            "successful offers",
            accepted,
            "split 2+2 succeeds twice, 19 books equal. One after issue 1 separates at posting 3.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
