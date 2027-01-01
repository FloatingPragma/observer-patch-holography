"""Read paid bilateral ranges independently of the two passive return counts."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "entries.py"))
MIXED = "3ac38cc1aa23fb1f0f6df00ebf6eabf45b11c7cd1dda88bef8e5fdf9061e0a67"
SHORT = "b9b7316e9a3ae02f6905cbecff1141f4c3d51a24dd373d9e8fb505383164b7fa"
HOMES = E["CORE"]
BUDGET = {"full": 2521, "short": 963, "bare": 966}


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def purchase(sites, prior, row, payer, q, words):
    """Independent ordinary service after clearance. The plus label persists."""
    near, intake, opening = (
        dict(zip(sites, column, strict=True)) for column in row[3:6]
    )
    first = {u: (opening[u] + sum(op < 11 for op in prior[u])) % 3 for u in sites}
    extra = Counter({payer: q})
    made = {u: bytearray() for u in sites}
    issues = Counter()
    lane = payer % 2
    left = sum(len(w) // 2 for w in words)
    while extra[640] < q:
        incoming = defaultdict(list)
        for u in sites:
            if u % 2 != lane:
                continue
            for _ in range(min(3, extra[u])):
                d = (first[u] + issues[u]) % 3
                v = near[u][d]
                made[u].append(8 + d)
                issues[u] += 1
                extra[u] -= 1
                extra[v] += 1
                if v != 640:
                    incoming[v].append(intake[v].index(u))
                left -= 1
                assert left >= 0
        for v, ranks in incoming.items():
            made[v].extend(11 + k for k in sorted(ranks))
            left -= len(ranks)
        lane = 1 - lane
    assert left == 0 and extra == Counter({640: q})
    assert [made[u].hex() for u in sites] == words
    return issues


def ranges(columns, q):
    return {
        (i, j): Q(columns[i][i] + columns[j][j] - columns[i][j] - columns[j][i], 3 * q)
        for i, j in combinations(HOMES, 2)
    }


def read(d):
    """Input to the section reader is exactly six labelled squared distances."""

    def g(i, j):
        between = d[min(i, j), max(i, j)] if i != j else 0
        return (d[0, i] + d[0, j] - between) / 2

    a, b, c = (g(i, i) for i in HOMES[1:])
    x, y, z = (g(i, j) for i, j in combinations(HOMES[1:], 2))
    assert (
        a > 0
        and a * b > x * x
        and a * b * c + 2 * x * y * z > a * z * z + b * y * y + c * x * x
    )
    result = {}
    for i in HOMES[1:]:
        j, k = sorted(set(HOMES[1:]) - {i})
        assert g(j, k) > 0
        # Inner product of two directed areas, divided by the other dot product.
        result[i] = (g(i, i) * g(j, k) - g(i, j) * g(i, k)) / g(j, k)
        assert 0 < result[i] < 1
    return result


def compare(words, inlets, kind, forecast):
    tape = words[0]
    assert all(
        11 <= v <= 13 and 8 <= w <= 10
        for v, w in zip(tape[::2], tape[1::2], strict=True)
    )
    # Set aside one block at the start. Measure by 0's own receipts.
    trips = 0
    for a in range(144, len(tape) - 143, 144):
        block = tape[a : a + 144]
        for i in (33, 65):
            sends = block.count(8 + E["DOORS"][0].index(i))
            returns = block.count(11 + inlets[0].index(i))
            assert sends == 24 and Q(returns, sends) == forecast[i]
        trips += 1
    assert trips == (10 if kind == "short" else 3)
    return trips


def branch_cycle(sites, prior, row):
    # A cleared pair cannot each have last paid the other.
    if 38 not in sites:
        return

    def last(u):
        paid = [v - 8 for v in prior[u] if v < 11]
        return paid[-1]

    assert (last(33), last(38)) != (1, 2)
    for a in range(3):
        for b in range(3):
            if (a, b) == (1, 2):
                continue
            i, j = a, b
            replies = 0
            for _ in range(8):
                while True:
                    i = (i + 1) % 3
                    v = row[3][sites.index(33)][i]
                    replies += v == 0
                    if v != 38:
                        break
                    j = (j + 1) % 3
                    if row[3][sites.index(38)][j] != 33:
                        break
            assert (i, j, replies) == (a, b, 3)


def following(sites, prior, row, forward, inlets, forecast):
    """Follow 219 single payments end to end, then give only 0's word to the test."""
    assert forward[:3] == row[:3] and len(forward[3]) == 219
    words = {u: bytes.fromhex(w) for u, w in zip(sites, forward[4], strict=True)}
    near = dict(zip(sites, row[3], strict=True))
    hand = {
        u: (d + sum(t < 11 for t in prior[u])) % 3
        for u, d in zip(sites, row[5], strict=True)
    }
    place = Counter()
    for grant in forward[3]:
        assert grant == place[7]
        u = 7
        while u != 640:
            assert words[u][place[u]] == 8 + hand[u]
            place[u] += 1
            v = near[u][hand[u]]
            hand[u] = (hand[u] + 1) % 3
            if v != 640:
                assert words[v][place[v]] == 11 + inlets[v].index(u)
                place[v] += 1
            u = v
    assert all(place[u] == len(w) for u, w in words.items())
    tape = words[0]
    assert len(tape) >= 146
    assert all(
        11 <= v <= 13 and 8 <= w <= 10
        for v, w in zip(tape[::2], tape[1::2], strict=True)
    )
    for i in (33, 65):
        heard = [
            inlets[0][tape[h + 1] - 11]
            for h in range(1, 144, 2)
            if tape[h] == 8 + E["DOORS"][0].index(i)
        ]
        assert len(heard) == 24 and set(heard) == {i, 7}
        assert Q(heard.count(i), 24) == forecast[i]
    return sum(map(len, words.values()))


def check():
    originals = load(E["OUT"], E["DIGEST"])
    panels = {
        False: iter(load(HERE / "mixed.json.gz", MIXED)),
        True: iter(load(HERE / "mixed_short.json.gz", SHORT)),
    }
    future = iter(
        load(
            HERE / "mixed_forward.json.gz",
            "7c7521407666c9d79152c6586fb96c7f275b62a6f192c9d205819779c430b4af",
        )
    )
    entries = 0
    blocks = Counter()
    tests = payments = 0
    for row, case in zip(originals, E["cases"](), strict=True):
        seed, reverse, kind, sites = case
        original, inlets = E["replay"](row, case)
        budget = BUDGET[kind]
        answers = []
        for q in (budget, budget - 1):
            columns = {}
            for u in HOMES:
                sale = next(panels[kind == "short"])
                assert sale[:-1] == [seed, reverse, kind, q, u]
                col = purchase(sites, original, row, u, q, sale[-1])
                payments += sum(col.values())
                tests += 1
                columns[u] = col
            closes = all(n % 3 == 0 for col in columns.values() for n in col.values())
            assert closes == (q == budget)
            if closes:
                for i in HOMES:
                    for j in HOMES:
                        assert columns[i][j] == columns[j][i]
                assert all(sum(col.values()) > q for col in columns.values())
            answers.append(read(ranges(columns, q)))
        branch_cycle(sites, original, row)
        actual, low = answers
        entries += following(sites, original, row, next(future), inlets, actual)
        blocks[kind] += compare(original, inlets, kind, actual)
        assert all(actual[u] != low[u] for u in (33, 65))
        assert actual[7] == (Q(8, 21) if kind == "short" else Q(21, 55))
        assert actual[33] == (Q(1, 3) if kind == "bare" else Q(3, 8))
        assert actual[65] == Q(1, 3)
        if kind == "full":
            assert [24 * (1 - actual[i]) for i in (33, 65)] == [15, 16]
    assert all(next(it, None) is None for it in panels.values())
    assert next(future, None) is None
    print("18 independent trains,", entries, "journal entries, 36 predicted counts")
    assert tests == 144 and blocks == {"full": 18, "short": 60, "bare": 18}
    print(tests, "purchases,", payments, "payments,", dict(blocks), "24-turn blocks")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
