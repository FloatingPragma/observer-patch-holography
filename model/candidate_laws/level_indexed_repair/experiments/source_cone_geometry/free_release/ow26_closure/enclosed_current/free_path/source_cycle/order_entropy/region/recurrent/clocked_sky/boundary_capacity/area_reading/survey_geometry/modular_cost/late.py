"""Read the six opening issues from 2 alone on the nested fork."""

from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys
import gzip
import json

F = run_path(str(Path(__file__).with_name("forks.py")))
trip, phase, doors = (F[name] for name in ("trip", "phase", "DOORS"))
TREE = F["TREE"]


def interval(h, reverse):
    _, path, end = trip(h, 7)
    if end != 2:
        return "PXPSP"
    tie = "PR" if reverse else "RP"
    return {
        1: "RXPSP",
        3: "RXPSP",
        5: tie + "XSP",
        7: "PXRSP",
        9: "PXRSP",
        11: "PX" + tie + "S",
    }[len(path)]


def late(w):
    return int("R" in w and w.index("R") > w.index("X"))


def ternary(w):
    return int("R" in w) + late(w)


def separated(w):
    """A reply, unless both it and the upstream credit precede X."""
    return int("R" in w and w.index("X") == 1)


def identity(w):
    return w


def tables(reverse):
    orbits = F["cycles"](7, 3, 120)
    decoders = []
    for project, k, number in [
        (late, 87, 358),
        (ternary, 50, 359),
        (separated, 41, 358),
        (identity, 41, 358),
        (None, 243, 358),
    ]:
        table, short = {}, set()
        for orb in orbits:
            h = min(orb)
            states = []
            for _ in range(120):
                states.append(h)
                h = trip(h, 7)[0]
            words = [interval(q, reverse) for q in states]
            tape = "".join("L" + w for w in words) * 2
            seq = tuple(map(project, words)) * 2 if project else tape
            for i, q in enumerate(states):
                j = (120 + i) * (1 if project else 6)
                key = seq[j - k : j]
                assert key not in table
                table[key] = q
                short.add(key[1:])
        assert len(table) == 360 and len(short) == number
        decoders.append((project, k, table))
    # Compare all word frequencies between lags 1 and 2.
    hist = {}
    for orb in orbits:
        h = min(orb)
        r = phase(h)
        words = []
        for _ in range(120):
            words.append(interval(h, reverse))
            assert phase(h) == r
            h = trip(h, 7)[0]
        tape = "".join("L" + w for w in words) * 2
        bits = list(map(late, words)) * 2
        assert sum(bits[:120]) == 5
        assert [sum(bits[i] * bits[i + j] for i in range(120)) for j in (5, 10)] == [
            int(r == 0),
            int(r == 2),
        ]
        assert sum(w[-1] == "S" for w in words) == (r == 0)
        hist[r] = [
            Counter(tape[6 * i - k : 6 * i] for i in range(120, 240)) for k in (62, 63)
        ]
    assert hist[1][0] == hist[2][0] and hist[1][1] != hist[2][1]
    return decoders


def signed(peers, words):
    code = {
        8: "S",
        9: "L",
        10: "X",
        11 + peers[2].index(25): "P",
        11 + peers[2].index(7): "R",
    }
    return "".join(code[i] for i in words[2])


def compare(row, decoders, ranks):
    peers, words = F["replay"](row, *row[:2])
    tape = signed(peers, words)
    hands = dict(zip(F["SITES"], row[3], strict=True))
    current = tuple((hands[v] - 1) % 3 for v in TREE)
    positions = [i for i, t in enumerate(tape) if t == "L"]
    seen = set()
    last = {u: None for u in TREE}
    place = Counter()
    history = []
    for i, start in enumerate(positions):
        # Predict just before launch. Read prior completed intervals only.
        if i >= 120:
            h = tuple(last.values())
            assert None not in h and h == current
            assert ranks[words[2][start - 243 : start]] == (row[1], h)
            for project, k, table in decoders:
                key = (
                    tuple(map(project, history[-k:]))
                    if project
                    else tape[start - k : start]
                )
                assert table[key] == h
            seen.add(h)
        prev, u = 2, 7
        length = 0
        while u in last:
            j = place[u]
            receipt, pay = words[u][j : j + 2]
            assert receipt == 11 + peers[u].index(prev) and 8 <= pay <= 10
            last[u] = pay - 8
            prev, u = u, doors[u][pay - 8]
            place[prev] += 2
            length += 1
        if i + 1 < len(positions):
            w = tape[start + 1 : positions[i + 1]]
            assert ternary(w) == (0 if u != 2 else 1 + (length > 5))
            assert separated(w) == (u == 2 and length != 5)
            assert interval(current, row[1]) == w
            history.append(w)
        current = trip(current, 7)[0]
    assert all(place[v] == len(words[v]) for v in TREE)
    assert len(seen) == 120
    return len(history), len(positions) - 120, seen


def small():
    raw = gzip.decompress(Path(__file__).with_name("supply.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "80ca8c25c0ce259175cca7b496a89e59e382dc78c9ed9899b24b92682662f748"
    )
    controls = json.loads(raw)
    prior = {}
    for amount, rows in zip((789, 792), controls, strict=True):
        if sys.argv[1:] == ["--acquire"]:
            assert json.loads(F["acquire"](amount, (2,))) == rows
        for rev, row in zip((False, True), rows, strict=True):
            peers, words = F["replay"](row, 2, rev, amount)
            tape = signed(peers, words)
            assert tape.count("L") == 45
            prefix, w, tail = tape.rsplit("L", 2)
            assert tail == "" and separated(w) == 1
            if amount == 789:
                assert w == "PXRSP"
                prior[rev] = prefix, words
            else:
                assert w == ("PXPRS" if rev else "PXRPS")
                old, books = prior[rev]
                assert prefix == old and all(words[u] == books[u] for u in TREE)


def shared_gate(rows, schemes):
    """Forecast before and after delivery of the same S at one launch of lead."""
    folder = next(
        p for p in Path(__file__).resolve().parents if (p / "service.c").exists()
    )
    upstream = run_path(str(folder / "openRSI/community/forks/upstream.py"))
    table, parity = upstream["decoder"]()
    # Sharp route-only test before the intervening launch.
    reach = schemes[0][2][2]

    def sharp(codes, n):
        for lag, k in enumerate((n, n - 1)):
            match = {(key[-k:], trip(trip(h, 7)[0], 7)[1:]) for key, h in codes.items()}
            assert (len(match) == len({w for w, p in match})) == (lag == 0)

    sharp(reach, 40)
    sharp(table, 44)
    a = (1, 2, 2, 0, 1, 1)
    b = (1, 2, 2, 1, 2, 1)
    keys = {h: k for k, h in reach.items()}
    assert keys[a][1:] == keys[b][1:]
    for lengths in [(7, 5), (1, 1), (8, 6)]:
        a, p, _ = trip(a, 7)
        b, q, _ = trip(b, 7)
        assert (len(p), len(q)) == lengths
    legal = set.union(*F["cycles"](7, 3, 120))
    for h in product(range(3), repeat=6):
        for _ in range(8):
            h = trip(h, 7)[0]
        assert h in legal
    total = close = 0
    for row in rows:
        seed, rev = row[:2]
        peers, books = F["replay"](row, seed, rev)
        tape = signed(peers, books)
        x = books[25]
        deliveries = [i for i, v in enumerate(x) if v == 11 + peers[25].index(2)]
        issued = [i for i, v in enumerate(x) if v == 10]
        counts = []
        for a, b in zip(deliveries, deliveries[1:]):
            start = x.index(10, a + 1, b)
            counts.append(sum(k < 11 for k in x[start + 1 : b]))
        launches = [i for i, c in enumerate(tape) if c == "L"]
        sent = [i for i, c in enumerate(tape) if c == "S"]
        assert len(sent) == len(deliveries)
        clips = []
        links = []
        for j, begin in enumerate(launches):
            assert sent[j] < begin
            if j:
                assert launches[j - 1] < sent[j]
                clips.append(tape[launches[j - 1] + 1 : sent[j] + 1])
            links.append(issued[tape.count("P", 0, begin) - 1])
        h = tuple((v - 1) % 3 for v in row[3][3:])
        for i in range(len(launches)):
            if i >= 66:
                # S at index i-1 precedes the intervening launch i-1.
                # Only observations at or before that particular S are read.
                z = table[tuple(counts[i - 46 : i - 1])]
                assert parity[tuple(c % 2 for c in counts[i - 52 : i - 1])] == z
                for project, k, look in schemes[rev][1:3]:
                    assert len(clips[i - 1 - k : i - 1]) == k
                    assert look[tuple(map(project, clips[i - 1 - k : i - 1]))] == z
                assert trip(z, 7)[0] == h
                assert deliveries[i - 1] < links[i]
                total += 1
            close += deliveries[i] >= links[i]
            h = trip(h, 7)[0]
    assert total == 4308 and close == 10
    print(
        "4308 matched forecasts at issue and receipt. Ten closer comparisons lack the ticket order."
    )


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = gzip.decompress(F["ARCHIVE"].read_bytes())
    assert sha256(data).hexdigest() == F["DIGEST"]
    if sys.argv[1:] == ["--acquire"]:
        assert F["acquire"]() == data
    else:
        assert not sys.argv[1:]
    schemes = [tables(r) for r in (False, True)]
    shared_gate(json.loads(data), schemes)
    assert schemes[0][2][2] == schemes[1][2][2]
    ranks = {}
    for rev, decoders in enumerate(schemes):
        code = dict(S=8, L=9, X=10, R=11 + rev, P=12 - rev)
        for suffix, h in decoders[-1][2].items():
            ranks[bytes(code[x] for x in suffix)] = (rev, h)
    assert len(ranks) == 720
    intervals = tests = 0
    seen = [set(), set()]
    for row, case in zip(
        json.loads(data), product(F["SEEDS"], (False, True)), strict=True
    ):
        assert tuple(row[:2]) == case
        n, m, states = compare(row, schemes[row[1]], ranks)
        intervals += n
        tests += m
        seen[row[1]].update(states)
        if case == (2, False):
            hands = dict(zip(F["SITES"], row[3], strict=True))
            h = tuple((hands[v] - 1) % 3 for v in TREE)
            for _ in range(43):
                h = trip(h, 7)[0]
            _, path, end = trip(h, 7)
            assert end == 2 and len(path) == 11
    small()
    assert intervals == 4828 and tests == 3876 and all(len(a) == 360 for a in seen)
    print(
        "2 reads 360 lists in each priority. 4828 intervals and 3876 forecasts per decoder."
    )


if __name__ == "__main__":
    main()
