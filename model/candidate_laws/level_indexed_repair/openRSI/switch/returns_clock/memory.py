"""Keep the same entrances. Change only which recorded return is read next."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "clock.py"))
TALLY = HERE.parents[1] / "community/path/tally"
P = run_path(str(TALLY / "check.py"))
N = Q["N"]


def trials(row):
    n, gain, states, tally = P["read"](row)
    assert n == N
    marks = Q["dates"](row)[Q["START"] :]
    stride = {7: 509, 13: 521}[gain]
    assert len(marks) == len(states)
    assert {b - a for a, b in zip(marks[:-n], marks[n:], strict=True)} == {stride}
    outside = [(a, c, d) for a, _, c, d in states]
    # All three schedules start on the same A receipts, after enrolment.
    left = Q["select"](outside, marks)
    right = Q["select"](outside, marks, 1)
    swaps = P["checked_restart"](outside[n:], tally[n:], n)
    paths = [tuple(t + n for t, _ in steps) for steps in swaps]

    # Locate each match in its exterior cycle. Reveal B only for scoring.
    slots = defaultdict(list)
    for i, e in enumerate(outside):
        slots[e].append(i)
    rank = {t: r for hits in slots.values() for r, t in enumerate(hits)}
    menus = defaultdict(list)
    for e, s in zip(outside[:n], states[:n], strict=True):
        menus[e].append(s[1])
    hist = [defaultdict(Counter) for _ in range(3)]
    returns = [Counter() for _ in range(3)]
    second_returns = [Counter() for _ in range(3)]
    one_tour = Counter()
    first = second = decoded = double = 0
    for u, v, w in zip(left, right, paths, strict=True):
        i = u[0]
        assert i == v[0]
        e = outside[i]
        doors = menus[e]
        d = len(doors)
        assert d == len(set(doors))
        first += u[1] == w[0]
        second += u[2] == w[1]
        for r, (a, b, c) in enumerate((u[1:4], v[1:4], w)):
            assert i < a < b < c and all(outside[t] == e for t in (a, b, c))
            answers = tuple(states[t][1] for t in (i, a, b, c))
            hist[r][e][answers[:3]] += 1
            returns[r].update(k for k in (1, 2, 3) if answers[k] == answers[0])
            if answers[2] == answers[0]:
                assert (b - i) % n == 0
                tours = (b - i) // n
                second_returns[r][tours] += 1
                if r == 2:
                    assert tours % 36 == 0 and tours > 0
                else:
                    assert 0 < tours <= 2 * d * d
            if a - i == n:
                one_tour[r] += 1
            if r == 2:
                continue
            assert max(a - i, b - a, c - b) <= d * d * n
            assert doors[(rank[i] + r) % d] == answers[3]
            if r == 0 and len(set(answers[:3])) == 1:
                double += 1
                assert a - i == b - a == c - b == d * d * n
            # Decode the setting from the exterior match count and elapsed
            # Q marks, without the initial Q value or any B reading.
            if d > 1:
                j = (rank[a] - rank[i]) % d
                inc = marks[a] - marks[i]
                k = (inc + j) % d
                assert ((inc + j - k) // d + j + 2 * k) % d == r
                decoded += 1

    for h in hist:
        for e, g in menus.items():
            assert h[e] == dict.fromkeys(product(g, repeat=3), 36 // len(g) ** 2)
    for count, third in zip(returns, (1980, 108, 864), strict=True):
        assert count == {1: 864, 2: 864, 3: third}
    assert double == 3 * 36 + 22 * 9 + 30 * 4
    assert decoded == 2 * (1980 - 108)
    assert one_tour[0] == (306 if gain == 7 else 426)
    assert one_tour[1] == 108 and one_tour[2] == 0
    assert all(t.total() == 864 for t in second_returns)
    assert set(second_returns[2]) == {36, 72}
    assert second_returns[2][72] in (156, 180, 194, 196)
    return first, second, decoded


def main():
    raw = decompress((TALLY / "restart.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "7055c97119debaad632de379f6d8a7c5ff4d69cbab4325f71f3c982830673724"
    )
    checks = [trials(row) for row in json.loads(raw) if row["funds"] == 170000]
    assert len(checks) == 12
    totals = tuple(map(sum, zip(*checks, strict=True)))
    print("Shared first and second endpoints. Decoded offsets.", totals)
    assert totals == (144, 0, 44928)
    print("Third returns per 1980 starts. Q: 1980. Shifted Q: 108. P: 864.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
