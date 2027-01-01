"""Read the signed surveys and verify the equal-volume test without the simulator."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "mixed.py"))
CORE = M["HOMES"]
PLAN = "fcb38535fc26d2513fe072e0fc5b9b2acb5df0a796e0efb088a8513974b5f607"
DIGEST = "edc1b54e46158b49d7f07792d4bc48776cd045b4ab6644c6b750a42ff9fb2b77"
Q = 5613
SITES = {
    "A": (7, 0, 33, 65, 38, 35, 128, 97, 135, 132),
    "B": (7, 0, 33, 65, 96, 38, 35, 56, 63, 60),
}
EXTRA_EDGES = {
    "A": ((33, 38), (38, 35), (65, 128), (128, 97), (128, 135), (135, 132)),
    "B": ((33, 96), (33, 38), (38, 35), (35, 56), (56, 63), (63, 60)),
}


def cases():
    for seed, reverse, kind in product((1477, 1901), (False, True), SITES):
        yield seed, reverse, kind, SITES[kind]


def geometry(columns, kind):
    d = M["ranges"](columns, Q)
    p = M["read"](d)
    assert p[7] == F(1, 3)
    a, b, c = (d[0, i] for i in CORE[1:])
    x, y, z = ((d[0, i] + d[0, j] - d[i, j]) / 2 for i, j in combinations(CORE[1:], 2))
    det = a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x
    area = a * b + b * c + a * c - x * x - y * y - z * z
    assert Q * det == 761 and Q * area == {"A": 4899, "B": 4915}[kind]
    assert a + b + c == 1 + area - det
    assert (
        tuple(Q * t for t in d.values())
        == {
            "A": (3187, 3273, 3291, 4016, 4070, 4328),
            "B": (3187, 3393, 3187, 4360, 3742, 4360),
        }[kind]
    )
    return p, tuple(sorted(d.values())), (det, area, (1 - p[33], 1 - p[65]))


def histogram(near, p):
    # Condition on the last numbered doors of 7 and 0. At 7 two
    # collector outlets are distinct. Exclude the single mutual pair.
    weights = {}
    for i, j in product(range(3), repeat=2):
        v = near[0][j]
        if v == 7 and near[7][i] == 0:
            continue
        weights[i, j] = 1 if v == 7 else 1 - p[v]
    unit = Q / sum(weights.values())
    return Counter({k: unit * w for k, w in weights.items()})


def visit(last, near, record=None):
    # One excess unit, paid until collection. The last issue advances
    # one numbered door before each payment.
    h = dict(zip(near, last, strict=True))
    u = 7
    while u != 640:
        h[u] = (h[u] + 1) % 3
        v = near[u][h[u]]
        if record:
            record(u, h[u], v)
        u = v
    return tuple(h.values())


def census(near, expected):
    # Enumerate the entire recurrent domain independently of the measured starts.
    remaining = set()
    for choice in product(range(3), repeat=len(near)):
        out = {u: near[u][i] for u, i in zip(near, choice, strict=True)}
        if all(out.get(v) != u for u, v in out.items()):
            remaining.add(choice)
    assert len(remaining) == 3 * Q
    for _ in range(3):
        start = state = min(remaining)
        observed = Counter()
        for _ in range(Q):
            remaining.remove(state)
            observed[state[:2]] += 1
            state = visit(state, near)
        assert state == start and observed == expected
    assert not remaining


def continuation(data, near, intake, start, p, expected):
    positions, raw = data
    assert len(positions) == Q + 3
    words = {u: bytes.fromhex(s) for u, s in zip(near, raw, strict=True)}
    at = Counter()

    def record(u, i, v):
        assert words[u][at[u]] == 8 + i
        at[u] += 1
        if v != 640:
            assert words[v][at[v]] == 11 + intake[v].index(u)
            at[v] += 1

    state = start
    seen = set()
    for j, cut in enumerate(positions):
        assert cut == at[7]
        if j < Q:
            seen.add(state)
        if j == Q:
            assert state == start and len(seen) == Q and at[0] == 2 * 2961
            assert Counter(s[:2] for s in seen) == expected
        state = visit(state, near, record)
    assert all(at[u] == len(w) for u, w in words.items())

    # Independently read immediate replies just from 0, using guard
    # admissions for the next payer after its final scored issue.
    tape = words[0]
    assert all(x >= 11 and y < 11 for x, y in zip(tape[::2], tape[1::2], strict=True))
    replies = {}
    for child in (33, 65):
        answers = [
            intake[0][tape[i + 1] - 11]
            for i in range(1, 2 * 2961, 2)
            if tape[i] == 8 + near[0].index(child)
        ]
        assert len(answers) == 987 and set(answers) == {7, child}
        replies[child] = answers.count(child)
        assert F(replies[child], 987) == p[child]
    return tuple(replies.values())


def check():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sections = {}
    layouts, hist, ranges = {}, {}, {}
    for case, (row, surveys, signal) in zip(cases(), json.loads(raw), strict=True):
        seed, reverse, kind, sites = case
        assert row[:3] == [seed, reverse, kind]
        near, intake, opening = (dict(zip(sites, s, strict=True)) for s in row[3:6])
        edges = {(0, v) for v in CORE[1:]} | set(EXTRA_EDGES[kind])
        assert Counter((i, j) for i in sites for j in near[i] if j != 640) == Counter(
            edges | {(j, i) for i, j in edges}
        )
        assert all(
            sorted(v for v in near[u] if v != 640)
            == sorted(v for v in intake[u] if v != -1)
            for u in sites
        )
        paid = M["purchase"](sites, dict.fromkeys(sites, ()), row, 7, 10800, row[6])
        prior = {u: bytes.fromhex(t) for u, t in zip(sites, row[6], strict=True)}
        assert all(paid[u] for u in sites)
        start = tuple((opening[u] + paid[u] - 1) % 3 for u in sites)
        cols = {}
        for key, (q, h, words) in zip(product((Q, Q - 1), CORE), surveys, strict=True):
            assert (q, h) == key
            issues = M["purchase"](sites, prior, row, h, q, words)
            assert all(issues[i] % 3 == 0 for i in sites) == (q == Q)
            if q == Q:
                # Whole-turn balance gives (3 I - T) N = 3 q I on this column.
                assert all(
                    3 * issues[i] - sum(issues[j] for j in near[i] if j != 640)
                    == 3 * q * (i == h)
                    for i in sites
                )
                cols[h] = issues
        p, lengths, reading = geometry(cols, kind)
        assert sections.setdefault(kind, reading) == reading
        assert ranges.setdefault(kind, lengths) == lengths
        forecast = histogram(near, p)
        if kind not in layouts:
            census(near, forecast)
            layouts[kind], hist[kind] = near, forecast
        assert layouts[kind] == near and hist[kind] == forecast
        replies = continuation(signal, near, intake, start, p, forecast)
        assert replies == {"A": (376, 385), "B": (432, 329)}[kind]
        print(seed, "reversed" if reverse else "ordinary", kind, replies)
    assert ranges["A"] != ranges["B"]
    assert sorted(hist["A"].values()) == [602] * 3 + [611] * 3 + [987] * 2
    assert sorted(hist["B"].values()) == [555] * 3 + [658] * 3 + [987] * 2
    change = sum(n * log(n) for n in hist["A"].values()) - sum(
        n * log(n) for n in hist["B"].values()
    )
    print("Pair entropy change in nats", change / Q)
    return sections


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
