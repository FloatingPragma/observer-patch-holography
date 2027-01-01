"""Project matched payment orders onto the spacing comparison at 19 and 40."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = next(p for p in HERE.parents if p.name == "level_indexed_repair")
G = run_path(str(BASE / "openRSI/switch/transit/intake/dial/radar/inquiry/spacing.py"))
IDS = G["R"]["ids"]
SHA = "5943d7e8938c75f4998db34dca99bb8ac7a0ae62fc378d73234d60e9e525f73e"
POINTS = ((2000, 0), (3000, 0), (2500, 500), (2500, 100))


def topology(books, paid):
    """One variable per issue. A matched receipt uses that issue plus d."""
    offset = [0]
    for word in books:
        offset.append(offset[-1] + len(word))
    outgoing = [[] for _ in range(offset[-1])]
    incoming = [0] * len(outgoing)
    seeds = []
    fixed = {}
    for u, book in enumerate(books):
        recv = iter(paid[u])
        count = prev = old = 0
        for pos, x in enumerate(book):
            if x < 3:
                node = offset[u] + pos
                shift = 0
                seeds.append(node)
                count += 1
                if u in (0, 7):
                    # A_i = 3000 i, B_i = 3000 i - p for issues on door 2.
                    assert x == (count - 1 + int(u == 7)) % 3
                    fixed[node] = (int(u == 7), 1000 * (count + int(u == 7)))
            else:
                r, v, s = next(recv)
                assert r == pos
                node = offset[v] + s
                shift = 1
            if pos:
                # time(node) > time(prev) + (old-shift) d
                outgoing[prev].append((node, old - shift))
                incoming[node] += 1
            prev = node
            old = shift
    order = [x for x in seeds if not incoming[x]]
    for k in order:
        for j, _ in outgoing[k]:
            incoming[j] -= 1
            if not incoming[j]:
                order.append(j)
    assert len(order) == len(seeds) and len(fixed) == 960
    return order, outgoing, fixed


def region(order, outgoing, fixed, d):
    """Max lower bound, min upper bound on p, least same-sponsor slack."""
    inf = float("inf")
    lower, upper, own = -inf, inf, inf
    a = [-inf] * len(outgoing)
    b = a.copy()
    for k in order:
        if k in fixed:
            u, t = fixed[k]
            # Each path ends at the next fixed issue. On paths from
            # sponsor 40 keep the common term -p implicit until here.
            if u == 0:
                lower = max(lower, b[k] - t)
                own = min(own, t - a[k])
                a[k], b[k] = t, -inf
            else:
                upper = min(upper, t - a[k])
                own = min(own, t - b[k])
                b[k], a[k] = t, -inf
        for j, move in outgoing[k]:
            inc = move * d
            if a[k] + inc > a[j]:
                a[j] = a[k] + inc
            if b[k] + inc > b[j]:
                b[j] = b[k] + inc
    return lower, upper, own


def accepted(bounds, shift):
    bits = []
    for p, d in POINTS:
        lo, hi, gap = bounds[d]
        ok = lo <= p - shift <= hi and gap >= 0
        if d == 100:
            ok = lo < p - shift < hi and gap > 0
        bits.append(str(int(ok)))
    return "".join(bits)


def check():
    assert IDS == (19, 8, 21, 38, 23, 10, 3, 40)
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    trials = defaultdict(dict)
    for pr, pair, hand, prep, _, _, both in json.loads(raw):
        for j, test in enumerate(both):
            trials[pr, tuple(pair), tuple(hand), j][prep] = test
    assert len(trials) == 648
    passes = Counter()
    matches = Counter()
    joint = defaultdict(list)
    missed = []
    for (pr, pair, hand, j), tests in trials.items():

        def outside(test):
            words, marks = test
            return [w for u, w in zip(IDS, words, strict=True) if u not in pair], marks

        selected = outside(tests[1]) == outside(tests[2])
        for prep in range(5):
            books = tuple(map(bytes.fromhex, tests[prep][0]))
            paid = G["D"]["routes"](pr, books)
            graph = topology(books, paid)
            bounds = {d: region(*graph, d) for d in (0, 100, 500)}
            bits = accepted(bounds, 0)
            passes[j, bits] += 1
            assert accepted(bounds, 3000 * j) == "1111"
            if selected:
                matches[j, bits] += 1
                if bits[-1] == "0":
                    assert pr and pair == (10, 3) and j == 1 and prep == 0
                    missed.append(hand)
                    if hand == (0, 0, 0, 0, 0, 1, 2, 1):
                        # Entries in the upper-bound proof, zero based.
                        assert paid[1][9:11] == [(18, 0, 29), (19, 6, 5)]
                        assert books[6][5:7] == bytes((0, 1))
                        assert (5, 6, 6) in paid[5] and (20, 5, 6) in paid[4]
                        assert paid[7][3] == (30, 4, 21)
                        assert graph[2][29] == (0, 27000)
                        assert (
                            sum(x < 3 for x in books[7][:32]) == 28
                            and books[7][31] == 1
                        )
            for delay, bound in bounds.items():
                joint[j, False, delay].append(bound)
                if selected:
                    joint[j, True, delay].append(bound)
    assert passes == {
        (0, "1111"): 1620,
        (1, "1111"): 830,
        (1, "1101"): 611,
        (1, "1000"): 179,
    }
    assert matches == {
        (0, "1111"): 50,
        (1, "1111"): 23,
        (1, "1101"): 25,
        (1, "1000"): 2,
    }
    assert sorted(missed) == [(0, 0, 0, 0, 0, 1, 2, 1), (0, 1, 0, 0, 1, 1, 2, 1)]
    for (j, _, d), rows in joint.items():
        lo, hi, gap = zip(*rows, strict=True)
        assert (max(lo), min(hi), min(gap)) == (
            d - 3000 * j,
            5000 - 3 * d - 3000 * j,
            1000 - 2 * d,
        )
    print("Four tests by start (0 for 40, 1 for 19)", passes)
    print("Selected subset", matches)
    print("All 3240 pass with 40's lead reduced by one turn on 19 starts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
