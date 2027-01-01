"""Two incoming clocks at 25 on a single deposit. See OUTER.md."""

from bisect import bisect_right
from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EX = HERE.parents[1] / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/"
    "boundary_capacity/area_reading/survey_geometry/modular_cost"
)
E = run_path(str(EX / "entries.py"))
END = "4925f2d53205508b1ea439621bee0e772e292b7df2c4c0ce02e9a92bcd312b52"


def tickets(row, case):
    """Positive or zero denotes the payee, ~i a receipt from i."""
    raw, priority = E["replay"](row, case)
    near = dict(zip(case[3], row[3], strict=True))
    words, incoming, outgoing = {}, defaultdict(list), defaultdict(list)
    for u, book in raw.items():
        words[u] = tuple(
            near[u][c - 8] if c < 11 else ~priority[u][c - 11] for c in book
        )
        for j, other in enumerate(words[u]):
            if other < 0:
                incoming[~other, u].append(j)
            elif other != 640:
                outgoing[u, other].append(j)
    assert incoming.keys() == outgoing.keys()
    payer = {
        (v, j): (u, i)
        for (u, v), times in incoming.items()
        for i, j in zip(outgoing[u, v], times, strict=True)
    }
    return words, incoming, outgoing, payer


def reading(path, reply):
    return max(3, (len(path) + 1) // 2) if reply else 6


def memory():
    (tour,) = E["cycles"](E["REGION"])
    digits = [reading(path, reply) for _, path, reply in map(E["move"], tour)]
    assert Counter(digits) == {3: 50, 4: 4, 5: 1, 6: 86}
    exact, shorter = {}, defaultdict(set)
    for i, d in enumerate(digits):
        past = tuple((digits + digits)[i : i + 141])
        exact[past[-41:]] = d
        shorter[past[-40:]].add((tour[i], d))
        if d == 5:
            assert (digits + digits)[i : i + 3] == [5, 6, 6]
    assert len(exact) == 141
    assert [v for v in shorter.values() if len(v) > 1] == [
        {((2, 1, 0, 1, 1), 4), ((2, 1, 2, 2, 1), 6)}
    ]
    return exact


def order_control(words, payer, anchors):
    """Check contraction for equal delays, or a prescribed order of issues."""
    degree, edges = {}, defaultdict(list)

    def before(a, b):
        edges[a].append(b)
        degree[b] = degree.get(b, 0) + 1

    contract = anchors is None
    for u, book in words.items():
        last = None
        for i in range(len(book)):
            event = (u, i)
            node = payer.get(event, event) if contract else event
            degree.setdefault(node, 0)
            if last is not None:
                before(last, node)
            if not contract and event in payer:
                before(payer[event], event)
            last = node
    if not contract:
        for a, b in zip(anchors, anchors[1:]):
            before(a, b)
    queue = deque(k for k, d in degree.items() if d == 0)
    while queue:
        for k in edges[queue.popleft()]:
            degree[k] -= 1
            if not degree[k]:
                queue.append(k)
    assert not any(degree.values())


def crossing(words, incoming, payer, i, reverse):
    # i is the zero-based index of the launch following the first repayment.
    b, d, f = incoming[2, 25][i + 1 : i + 4]
    pulses = incoming[12, 25]
    k = bisect_right(pulses, b) - 1
    p, q, r = (pulses[k + j] for j in (0, 7, 14))
    assert p < b < d < q < r < f
    assert [bisect_right(pulses, j) - k for j in (b, d, f)] == [1, 7, 15]
    a2 = [payer[25, j] for j in (b, d, f)]
    a12 = [payer[25, j] for j in (p, q, r)]

    def periods(u, seq):
        x, y, z = (j for _, j in seq)
        return words[u][x : y + 1], words[u][y : z + 1]

    pair = periods(2, a2)
    assert pair[0] == pair[1] == (25, ~25, 7, ~25, 640, ~25, 25)
    bank = periods(12, a12)
    assert all(
        tuple(v for v in w if v >= 0) == (25,) + (640, 640, 25) * 7 for w in bank
    )
    assert [w.count(~25) for w in bank] == ([3, 2] if reverse else [2, 3])
    # In the free-transfer control, put the two senders' issues in
    # alternating order. Equally spaced anchors give both repetitions.
    order = (a2, a12) if reverse else (a12, a2)
    return [event for both in zip(*order, strict=True) for event in both], bank


def full(row, case, table):
    words, incoming, outgoing, payer = tickets(row, case)
    reverse = case[1]
    # Only this loop constructs the readings, from the local book at 25.
    reads, starts = [], []
    arrivals = incoming[2, 25]
    for left, right in zip(arrivals, arrivals[1:]):
        s = words[25].index(2, left + 1, right)
        starts.append(s)
        reads.append(sum(x >= 0 for x in words[25][s + 1 : right]))
    assert len(reads) >= 400
    pulse = [bisect_right(incoming[12, 25], j) for j in starts]
    assert pulse[0] <= 8 and max(b - a for a, b in zip(pulse, pulse[1:])) <= 8
    for i in range(49, len(reads)):
        assert table[tuple(reads[i - 41 : i])] == reads[i]

    # Reconstruct the independent interior route by directed ordinal.
    deliver = {sent: got for got, sent in payer.items()}
    anchors, pairs = [], []
    for i, (s, w) in enumerate(zip(starts, reads, strict=True)):
        _, start = deliver[25, s]
        assert outgoing[2, 7][i] == start + 1
        u, j = deliver[2, start + 1]
        path = []
        while u != 2:
            path.append(u)
            if words[u][j + 1] == 640:
                break
            u, j = deliver[u, j + 1]
        assert w == reading(path, u == 2)
        if w in (4, 5):
            assert not any(
                t < 0 and t != ~12 for t in words[25][s + 1 : arrivals[i + 1]]
            )
            assert words[25][s + 1 : arrivals[i + 1]].count(~12) == w + int(reverse)
            _, end = payer[25, arrivals[i + 1]]
            assert words[2][start : end + 1] == (~25, 7, ~25, 640, ~7, 25)
        if w == 5:
            assert path == [7, 0, 65, 0, 33, 38, 33, 0, 7]
            assert reads[i : i + 3] == [5, 6, 6]
            seq, pair = crossing(words, incoming, payer, i, reverse)
            if case[0] == 1477 and not pairs:
                assert i == 40
                seen = tuple(sorted(deliver[e][1] + 1 for e in seq))
                assert seen == (
                    (643, 644, 658, 661, 675, 676)
                    if reverse
                    else (641, 643, 657, 658, 673, 675)
                )
            anchors.extend(seq)
            pairs.append(pair)
    order_control(words, payer, None)
    order_control(words, payer, anchors)
    return reads, pairs


def end_cases():
    for reverse, seed in product((False, True), (404, 2262)):
        yield seed, reverse, "bare", E["START"] + E["CORE"]


def ends(archive):
    joint = {}
    for row, case in zip(archive, end_cases(), strict=True):
        seed, reverse, _, _ = case
        words, incoming, outgoing, payer = tickets(row, case)
        key = tuple(words[u] for u in E["CORE"]) + (words[2][:3620],)
        assert joint.setdefault(reverse, key) == key
        last = outgoing[2, 7][-1]
        assert len(outgoing[2, 7]) == 604 and last == 3619
        when = incoming[25, 12][1574]
        stock = E["DEPTH"] + 1575 - sum(x >= 0 for x in words[12][: when + 1])
        assert stock == (9 if seed == 404 else 6)
        assert words[12][when + 1 : when + 8] == (25, 640, 640, 25, 640, 640, ~25)
        assert words[12][when + 8 : when + 12] == (
            (25, 640, 640, 25) if seed == 404 else (25,)
        )
        _, s = payer[2, last - 1]
        assert payer[25, s - 1] == (12, when + 1)
        assert words[25][s] == 2
        assert words[25][:s].count(~12) == (4123 if seed == 404 else 4124)
        suffix = words[2][last + 1 :]
        assert suffix == ((~25, 640, ~7, 25) if seed == 404 else (~7, 640))
        assert words[25][s + 1 :] == (
            (~12, 12, ~12, 640, ~12, 2, ~2, 12) if seed == 404 else (~12, 12, ~12, 640)
        )
        got = {issue: receipt for receipt, issue in payer.items()}
        node, path = (2, last), []
        while True:
            u, j = got[node]
            if u == 2:
                break
            path.append(u)
            node = (u, j + 1)
        assert path == [7, 0, 65, 0, 33, 0, 7]


def check(native):
    data = decompress(E["OUT"].read_bytes())
    control = decompress((EX / "last.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest() == E["DIGEST"] and sha256(control).hexdigest() == END
    )
    if native:
        assert E["acquire"]() == data and E["acquire"](end_cases()) == control
    table = memory()
    panels = {}
    for row, case in zip(json.loads(data), E["cases"](), strict=True):
        if case[2] == "full":
            panels[case[:2]] = full(row, case, table)
    for seed in E["SEEDS"]:
        (x, a), (y, b) = [panels[seed, r] for r in (False, True)]
        assert x == y
        assert len(a) == len(b) == 4
        for first, second in zip(a, b, strict=True):
            assert first[0] == second[1] and first[1] != second[0]
    count = sum(len(x) for x, _ in panels.values())
    assert count == 3620
    ends(json.loads(control))
    print(
        "Six full banks, 3620 windows, 3326 forecasts, 24 crossings and four end controls"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert sys.argv[1:] in ([], ["--native"])
    check(bool(sys.argv[1:]))
