"""Rational price dimensions for two endpoint clocks. See PRICE_RANK.md."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PANEL = (2, 3, 4, 13, 115, 116, 312, 313, 317, 380, 381, 520, 521)
KEYS = [[r, 0, 0, 0, 113, 118] for r in (False, True)]


def odd_primes(n):
    # Square class of a positive integer.
    assert n > 0
    result = set()
    p = 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            result ^= {p}
        p += 1
    if n > 1:
        result ^= {n}
    return frozenset(result)


def relative_rank(pairs, base):
    # The class of L/R is that of LR. Division of classes is symmetric difference.
    classes = {x: odd_primes(a * b) for x, (a, b) in pairs.items()}
    pivots = {}
    for x in sorted(classes):
        row = classes[x] ^ classes[base]
        while row:
            p = max(row)
            if p not in pivots:
                pivots[p] = row
                break
            row ^= pivots[p]
    return len(pivots)


def complete_counts(two, records):
    # Build the two-reader decoder before using the archived readings.
    predicted = {x: two["prediction"](x) for x in range(1041)}
    decode = {two["message"](v): x for x, v in predicted.items()}
    assert len(decode) == 1041
    c = two["C"]
    c["balance"]()
    answer = {}
    for key, *rows in records:
        counts = {}
        for idx, (label, cuts, _) in enumerate(rows):
            measured = two["advances"](cuts)
            x = decode[two["message"](measured)]
            assert x == label == idx and measured == predicted[x]
            # The archive gives five purchases at every split. Use the
            # complete-turn theorem for the continuation to purchase 104.
            n, _ = c["predict"](x)
            counts[x] = n[19], n[40]
            assert counts[x] == (12 * (832 + x), 12 * (1872 - x))
        assert len(counts) == 1041
        if answer:
            assert counts == answer
        answer = counts
    return answer


def gap_histogram(marks):
    return Counter((i % 3, b - a) for i, (a, b) in enumerate(zip(marks, marks[1:]), 2))


def verify_panel(laps):
    # A single fixed term may be added to each full block price.
    for k, slot, cycle in ((0, 0, [3, 1, 3, 2, 3, 0]), (1, -1, [3, 2, 3, 0, 3, 1])):
        word = b"".join(bytes.fromhex(w[slot]) for w, _ in laps)
        marks = [i for _, raw in laps for i in raw[k]]
        m, rem = divmod(len(marks), 3)
        assert rem == 0 and word == bytes(cycle) * m
        hist = gap_histogram(marks)
        for phase in range(3):
            assert sum(v for (j, _), v in hist.items() if j == phase) == m - (
                phase == 1
            )
        if k == 0:
            assert hist.pop((2, 2)) == 1
            assert {d for j, d in hist} <= {0, 3, 6}
        else:
            assert {d for j, d in hist} <= {0, 3}


WEIGHTS = {
    3: 7382,
    4: 3944,
    116: -6557,
    317: -15000,
    662: 6189,
    663: 56,
    723: 9098,
    728: -52,
    1027: -5059,
}


def margin(panel):
    """Integer signs certify a uniform error greater than 1/400."""
    assert panel.keys() == WEIGHTS.keys()
    weighted = {}
    for x, w in WEIGHTS.items():
        a, b = (832 + x) * 10**20, 1872 - x
        k = isqrt(a // b)
        assert k * k * b <= a < (k + 1) ** 2 * b
        weighted[x] = (400 * w + abs(w)) * (k + (w > 0))
    for i in (0, 1):
        cols = set().union(*(row[i] for row in panel.values()))
        assert (-1, -1) in cols
        for j in cols:
            if i == 0:
                assert sum(w * panel[x][i][j] for x, w in WEIGHTS.items()) > 0
            else:
                assert sum(w * panel[x][i][j] for x, w in weighted.items()) < 0


def read_full(directory, two, records, forecast):
    tangent = run_path(str(directory / "tangent.py"))
    modular = run_path(str(directory / "modular_source.py"))
    read = two["W"]["R"]["read"]
    full = [{}, {}]
    panels = [{}, {}]
    for source, digest in [
        ("cycles", two["C"]["DIGEST"]),
        ("tangent", tangent["DIGEST"]),
        ("modular_source", modular["DIGEST"]),
    ]:
        archive = read(directory / (source + ".json.gz"), digest)
        assert [key for key, *_ in archive] == KEYS
        for key, *rows in archive:
            rev = int(key[0])
            for grant, start, *laps in rows:
                if source == "modular_source":
                    x = grant[0]
                    if tuple(grant) != (x, 1040 - x, 0, 0, 0, 0):
                        continue
                else:
                    x = grant[1]
                    assert grant == [3, x, 10, 1040 - x]
                assert len(laps) == 104 and start == [121, 122]
                # Link to the first five purchases by the signed-book digests.
                _, cuts, _ = records[rev][x + 1]
                for cut, lap in zip(cuts, laps[:5], strict=True):
                    raw = json.dumps(lap, separators=(",", ":")).encode()
                    assert sha256(raw).hexdigest() == cut[-1]
                measured = tuple(sum(len(raw[i]) for _, raw in laps) for i in (0, 1))
                assert measured == forecast[x]
                full[rev][x] = measured
                if x in WEIGHTS:
                    row = []
                    for i in (0, 1):
                        counts = gap_histogram([k for _, raw in laps for k in raw[i]])
                        assert sum(counts.values()) + 1 == measured[i]
                        counts[(-1, -1)] = 1
                        row.append(counts)
                    assert panels[rev].setdefault(x, row) == row
                if x in PANEL:
                    verify_panel(laps)
    assert full[0] == full[1] and len(full[0]) == 23
    for panel in panels:
        margin(panel)
    print("Nine full blocks, both priorities: relative error exceeds 1/400")
    return full[0]


def window_bound(k):
    """Check connectivity, count edges, and bound the augmented count rank."""
    n = 2 ** (k - 1)
    edges = [
        ((i, w), ((i + 1) % 3, (2 * w + b) % n))
        for i in range(3)
        for w in range(n)
        for b in range(2)
    ]
    seen = {(0, 0)}
    while True:
        nxt = seen | {b for a, b in edges if a in seen}
        if nxt == seen:
            break
        seen = nxt
    assert len(seen) == 3 * n and len(edges) == 6 * n
    rank = len(seen) - 1
    ends = sum(i == 0 for i, w in seen)
    assert ends == n
    return len(edges) - rank + (ends - 1) + 1


def check(directory=HERE):
    two = run_path(str(directory / "two_cuts.py"))
    records = two["W"]["R"]["read"](directory / "two_cuts.json.gz", two["DIGEST"])
    assert [key for key, *_ in records] == KEYS
    counts = complete_counts(two, records)
    measured = read_full(directory, two, records, counts)
    selected = {x: measured[x] for x in PANEL}
    # Hand certificate on the small measured panel. At each step,
    # one prime occurs in just that row among the remaining rows.
    classes = {x: odd_primes(a * b) for x, (a, b) in selected.items()}
    assert classes.pop(520) == frozenset()
    for x, prime in zip(
        (2, 3, 4, 115, 116, 313, 317, 380, 381, 521, 312, 13),
        (139, 167, 467, 947, 439, 1559, 383, 373, 1213, 193, 3, 5),
        strict=True,
    ):
        assert [j for j, s in classes.items() if prime in s] == [x]
        del classes[x]
    assert not classes
    assert Q(*counts[520]) == 1 and Q(*counts[521]) == Q(1353, 1351)
    assert relative_rank({x: counts[x] for x in (520, 521)}, 520) == 1
    for pairs, rank in ((selected, 12), (measured, 14), (counts, 272)):
        assert relative_rank(pairs, 520) == relative_rank(pairs, 2) == rank
        print(len(pairs), "splits, relative rank", rank, "price bound", rank + 2)
    for i in (0, 1):
        assert {v[i] for v in counts.values()} == {12 * j for j in range(832, 1873)}
        assert len({odd_primes(v[i]) for v in counts.values()}) == 914
    assert 2 * window_bound(6) == 258 < 274
    assert window_bound(8) == 513 < 914
    print("Six bits allow 258 combined. Eight allow 513 locally versus 914.")
    # At 19: one constant, one number of turns and six counts.
    # At 40: one constant, one number of turns and three counts.
    assert 8 + 5 < 12 + 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
