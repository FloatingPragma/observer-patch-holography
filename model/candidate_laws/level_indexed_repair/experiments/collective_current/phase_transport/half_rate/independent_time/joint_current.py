"""Interleaved receipt histories and a pair of oriented currents at U."""

from collections import Counter
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import groupby, pairwise
from json import dumps, loads
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "passive_current.py"))
P = R["P"]
T = run_path(str(HERE / "turn_pair.py"))
U, PAYER, S, C = 65180, 65157, 65171, 65183
EXTRA = (2046, 2026, 1576, 2005, 2015, 1641, 1623, 2008, 1618)
FILE = HERE / "joint_current.json.gz"


def acquire():
    result = []
    for m in (2, 3):
        old = T["archive"](m)
        data = T["acquire"](m, EXTRA)
        print(m, sha256(data).hexdigest(), flush=True)
        for level, rev, flip, plan, pulses, assays, books in loads(data):
            a, b, ref = old.pop((level, rev, flip, plan))
            assert pulses == a and assays == b
            assert all(books.pop(k) == v for k, v in ref.items())
            assert len(books) == 9
            result.append([level, rev, flip, plan, books])
        assert not old
    return dumps(result, sort_keys=True, separators=(",", ":")).encode()


DIGEST = "2f3273d720277f8f44b2ee9cdc4531427f10365ac31c207b12ef4b39074c5a3a"


@cache
def layout(level, flip):
    ref = P["layout"](202, False)[1]
    sites, at = P["layout"](level, flip)
    address = {v: at[k] for k, v in ref.items() if v in R["PANEL"]}
    back = {v: u for u, v in address.items()}
    chart = {
        v: tuple(tuple(back.get(n) for n in line) for line in sites[k])
        for v, k in address.items()
    }
    assert len(address) == 24
    return chart, address


def measure(chart, books, stop):
    words = {v: w.translate(P["STRIP"]) for v, w in books.items()}
    pos = Counter()
    flow = [0] * 7

    @cache
    def match(a, v, n):
        start = match(a, v, n - 1) + 1 if n > 1 else 0
        return words[a].index(chart[a][0].index(v), start)

    def trace(v, j):
        for k in range(pos[v], j + 1):
            x = words[v][k]
            if x >= 3:
                a = chart[v][1][x - 3]
                if a in books:
                    n = words[v].count(x, 0, k + 1)
                    idx = match(a, v, n)
                    assert books[a][idx] // 8 == books[v][k] // 8
                    trace(a, idx)
            else:
                for d, t in R["WEIGHT"].get((v, chart[v][0][x]), ()):
                    flow[d] += t
            pos[v] += 1

    series = []
    expected = (PAYER, S) * stop
    for incoming, group in groupby(enumerate(words[U]), lambda q: q[1] >= 3):
        if not incoming:
            continue
        entries = list(group)
        senders = [chart[U][1][x - 3] for _, x in entries]
        marks = [v for v in senders if v in (PAYER, S)]
        if not marks:
            continue
        assert marks == [expected[len(series)]]
        flow = [0] * 7
        trace(U, entries[-1][0])
        series.append((int(C in senders), tuple(flow)))
        if len(series) == 2 * stop:
            break
    match.cache_clear()
    assert len(series) == 2 * stop
    return tuple(zip(*series[8:], strict=True))


def wedge(j, k):
    return j[1] * k[5] - k[1] * j[5]


def rotating(seq):
    ab = tuple((t[1], t[5]) for t in seq)
    assert all((c, d) == (-b, a) for (a, b), (c, d) in pairwise(ab))
    assert [sum(x * x for x in v) for v in seq] == [2, 1] * 6
    starts = [ab[i : i + 8] for i in range(4)]
    assert Counter(starts) == Counter(ab[i : i + 8] for i in range(1, 5))
    assert Counter(starts) != Counter(w[::-1] for w in starts)
    assert Counter(starts) == Counter(
        tuple((a, -b) for a, b in w[::-1]) for w in starts
    )
    for j in range(2):
        one = [tuple(v[j] for v in w) for w in starts]
        assert Counter(one) == Counter(w[::-1] for w in one)
        assert [sum(w[0] * w[t] for w in one) for t in range(8)] == [2, 0, -2, 0] * 2
        assert sum(w[0][j] * w[1][1 - j] for w in starts) == 2 * (-1) ** j


def passive():
    for key, raw in sorted(P["load"]().items()):
        level, _, flip = map(int, key.split("/"))
        chart, address = layout(level, flip)
        counts = Counter()
        misses = Counter()
        for books in P["trials"](raw):
            bits, flow = measure(
                chart,
                {v: books[k] for v, k in address.items()},
                12 if level == 202 else 10,
            )
            omega = tuple(wedge(a, b) for a, b in pairwise(flow[:12]))
            slow = int(bits[0] != bits[2])
            assert omega[:3] == (slow,) * 3
            counts[slow, omega == (slow,) * 11] += 1
            if level != 202:
                continue
            assert flow[:12] == flow[:4] * 3
            if slow:
                rotating(flow[:12])
                assert flow[0][1] == 2 * bits[0] - 1 and flow[0][5] == 0
            else:
                assert all(tuple(-x for x in a) == b for a, b in pairwise(flow[:12]))
                assert sum(x * x for x in flow[0]) in (2, 3)
            misses[bits[12:] != bits[:4], flow[12:] != flow[:4]] += 1
            assert omega[0] == int(bits[8] != bits[10])
        if level == 202:
            assert counts == {(1, True): 5, (0, True): 91}
            assert misses == {(True, True): 16, (False, True): 61, (False, False): 19}
        else:
            assert counts == {(1, False): 5, (0, True): 3, (0, False): 88}
        print(key, counts, misses)


def pulses():
    data = decompress(FILE.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    baseline = T["archive"](2) | T["archive"](3)
    if "--repeat" in sys.argv:
        assert acquire() == data
    counts = Counter()
    for level, rev, flip, plan, extra in loads(data):
        chart, address = layout(level, flip)
        bare = baseline.pop((level, rev, flip, plan))[2]
        assert not bare.keys() & extra.keys() and len(extra) == 9
        books = bare | extra
        bits, flow = measure(
            chart, {v: bytes.fromhex(books[str(k)]) for v, k in address.items()}, 10
        )
        omega = tuple(wedge(a, b) for a, b in pairwise(flow))
        slow = int(plan in ("1", "2", "3", "4", "13", "24"))
        assert omega[0] == slow
        counts[level, slow, omega == (slow,) * 11] += 1
        if level == 202:
            assert slow == int(bits[8] != bits[10])
            ab = [(t[1], t[5]) for t in flow]
            if slow:
                assert ab[0] == (
                    (1, 1)
                    if plan == "4"
                    else (-1, 0)
                    if plan in ("1", "3", "13")
                    else (1, 0)
                )
                assert all(
                    (c, d) == (-b, a)
                    for (a, b), (c, d) in pairwise(ab[int(plan == "4") :])
                )
            else:
                assert all((c, d) == (-a, -b) for (a, b), (c, d) in pairwise(ab))
    assert not baseline
    assert counts == {
        (202, 0, True): 24,
        (202, 1, True): 24,
        (5, 0, False): 12,
        (5, 1, False): 12,
    }
    print(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    passive()
    pulses()
