"""First waits and their reversal, with a constructive optimum over periodic prices."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import accumulate, product
import json
from pathlib import Path
from runpy import run_path

ROOT = next(
    p
    for p in Path(__file__).resolve().parents
    if (p / "openRSI/community/path/tally").is_dir()
)
TALLY = ROOT / "openRSI/community/path/tally"
P = run_path(str(TALLY / "check.py"))
Q = run_path(str(ROOT / "openRSI/switch/returns_clock/clock.py"))
N = 55
STARTS = 36 * N
DIGEST = "7055c97119debaad632de379f6d8a7c5ff4d69cbab4325f71f3c982830673724"


def unmatched(data):
    """Total variation from endpoint reversal, in units of one trial."""
    reverse = Counter({(b, a, t): v for (a, b, t), v in data.items()})
    return (data - reverse).total()


def endpoints(outside, q, p):
    """Select first endpoints directly by scanning the measured clock lists."""
    width = Counter(outside[:N])
    groups = defaultdict(list)
    for i, e in enumerate(outside):
        groups[e].append(i)
    for i in range(N, N + STARTS):
        e = outside[i]
        visits = groups[e]
        first = bisect_right(visits, i)
        high, low = divmod(p[i] % 36, 6)
        base = visits[first + low]
        end_p = next(
            t for t in range(base, base + 36 * N, N) if p[t] % 36 == 6 * low + high
        )
        d = width[e]
        k, j = divmod(q[i] % (d * d), d)
        answer = [end_p]
        for offset in (0, 1):
            target = k + d * ((offset - j - k) % d)
            # Independent scan of every successive exterior match.
            answer.append(
                next(
                    visits[first + r - 1]
                    for r in range(1, d**3 + 1)
                    if r % d == j and q[visits[first + r - 1]] % (d * d) == target
                )
            )
        assert all(t > i and outside[t] == e for t in answer)
        yield i, answer


def best(edges):
    """Maximum weight set of chords crossing pairwise, ordered by left endpoint."""
    if not edges:
        return []
    (a, b, w), *rest = edges
    take = [(a, b, w)] + best([e for e in rest if a < e[0] < b < e[1]])
    skip = best(rest)
    return max((take, skip), key=lambda s: sum(z for _, _, z in s))


def minimum(records):
    """Construct positive integer gap prices attaining the combinatorial bound."""
    pairs = Counter()
    tours = defaultdict(Counter)
    folded = Counter()
    direct = Counter()
    bit = Counter()
    for (a, b, t), count in records.items():
        k, r = divmod(t, N)
        assert r == (b - a) % N
        pairs[a, b, 0] += count
        direct[a, b, r] += count
        bit[a, b, r >= 28] += count
        folded[a, b, min(r, N - r)] += count
        if a != b:
            tours[a, b][k] += count
    assert unmatched(pairs) == unmatched(folded) == 0
    assert unmatched(records) == unmatched(direct) == unmatched(bit) == 1116
    edges = []
    for (a, b), hist in tours.items():
        if a < b:
            score = (hist & tours[b, a]).total()
            if score:
                edges.append((a, b, score))
    selection = best(sorted(edges))
    target = 1116 - 2 * sum(s for _, _, s in selection)
    points = sorted(t for a, b, _ in selection for t in (a, b))
    assert len(set(points)) == 2 * len(selection) > 0
    prices = [1] * N
    for u, v in zip(points, points[1:] + points[:1], strict=True):
        prices[u] += N - (v - u) % N
    dates = list(accumulate(prices, initial=0))
    assert min(prices) > 0 and all(
        2 * (dates[b] - dates[a]) == dates[N] for a, b, _ in selection
    )
    weighted = Counter()
    for (a, b, t), count in records.items():
        duration = ((a + t) // N) * dates[N] + dates[b] - dates[a]
        assert duration > 0
        weighted[a, b, duration] += count
    assert unmatched(weighted) == target
    return target


def audit(row):
    n, gain, states, p = P["read"](row)
    outside = [s[:1] + s[2:] for s in states]
    q = Q["dates"](row)[81:]
    assert n == N and len(q) == len(states)
    assert {b - a for a, b in zip(q[:-N], q[N:], strict=True)} == {7: {509}, 13: {521}}[
        gain
    ]
    data = [Counter() for _ in range(3)]
    for i, answers in endpoints(outside, q, p):
        for store, t in zip(data, answers, strict=True):
            store[i % N, t % N, t - i] += 1
    for counts in data:
        assert counts.total() == STARTS
        pairs = Counter()
        for (a, b, _), v in counts.items():
            pairs[a, b] += v
        for a, b in product(range(N), repeat=2):
            d = outside[:N].count(outside[a])
            assert pairs[a, b] == (36 // d if outside[a] == outside[b] else 0)
    site = row["sites"][-2]
    optima = tuple(map(minimum, data))
    if gain == 13:
        assert optima == (1084, 1050, 1050)
    elif site == 5:
        assert optima == (1086, 976, 976)
    else:
        assert optima == (1084, 992, 992)
    return site, "D at A" if gain == 7 else "D at C", optima


def main():
    raw = decompress((TALLY / "restart.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    scored = Counter(audit(row) for row in json.loads(raw) if row["funds"] == 170000)
    assert len(scored) == 6 and set(scored.values()) == {2}
    for key in sorted(scored):
        print(key)
    print("12 releases, 3 schedules, 1,116 unmatched per 1,980 starts at A.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
