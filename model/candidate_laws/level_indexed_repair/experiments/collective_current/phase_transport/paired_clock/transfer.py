"""Annihilation, retained occupancy and the outgoing counts on the eight stripes."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "transfer_run.py"))
READ = run_path(str(HERE / "read.py"))
S = LAB["S"]
X, Y, M, N, P = LAB["GATES"]
DIGEST = "4a82646d1ec69ad27a50eb8cefc40a99834000b1bfb9e788d80a814212f71a76"
TEST_DIGEST = "1748d7805b56b0ee34ba5e4e50a4e3439f72cf81966049b830f1e5aa31197a6a"
TURN_DIGEST = "daab40e7db6f4cf33b3ff0c2bc2139ede39087e5d7921a05e8817725774f8e5e"
TURN_TEST_DIGEST = "c9615b7c42fa26a8a8602ee21ff00b3b0dba185ba2e827914d9e5f613168e9ca"


def records(test, turn=False):
    key = (("FILE", "TEST"), ("TURN", "TURN_TEST"))[turn][test]
    digest = ((DIGEST, TEST_DIGEST), (TURN_DIGEST, TURN_TEST_DIGEST))[turn][test]
    raw = gzip.decompress(LAB[key].read_bytes())
    assert sha256(raw).hexdigest() == digest
    for row, design in zip(json.loads(raw), LAB["trials"](test, turn), strict=True):
        given, inner, outer, logs, alternate = row
        assert tuple(given) == design
        level, rot, desc, q, anchor, short = design
        if level == 5:
            assert inner == outer
        assert len(bytes.fromhex(inner)) == len(bytes.fromhex(outer)) == 32
        assert not alternate
        width = LAB["radius"](level, short, False)
        sites, keep, _, offsets = LAB["placement"](level, rot, anchor, width)
        books = {}
        for x, word in zip(keep, logs, strict=True):
            h = sites[x]
            # As in Settlement.journal, read only the operation and side.
            ops = bytes(b & 7 for b in bytes.fromhex(word))
            books[x] = tuple(READ["READ"]["decode"](h, offsets[h], desc, ops.hex()))
        yield design, books


def closed(book):
    credit = 0
    for group in READ["READ"]["groups"](book):
        credit += len(group)
        yield credit, group


def prepare(books):
    """Read the seven settings without the opening or the gate readings."""
    _, first = next(closed(books[S]))
    q = ("0", "2", "01", "12").index(first)
    for i, (x, sides) in enumerate(zip(LAB["DRIVE"], ("10", "10", "10", "21", "12"), strict=True)):
        debit = next(op for op in books[x] if op < 3)
        q |= sides.index(str(debit)) << (2+i)
    return q


def scatter(q):
    """The rule for all seven inputs. Compute all three deficit indicators."""
    a, b, l, m, n, u, v = (q >> j & 1 for j in range(7))
    bins = [a+b, u+v, u]  # remaining at rest, main output, extra output
    survivors = []
    for present, order in ((n, (2, 1)), (m, (0, 2, 1)), (l, (2, 0, 1))):
        for i in order:
            if present and bins[i]:
                bins[i] -= 1
                present = 0
                break
        survivors.append(present)
    return (*bins, *survivors)


def signal(book, credit):
    """Size less one for the closed intake starting at the specified local credit."""
    return next((len(s)-1 for j, s in closed(book) if j-len(s)+1 == credit), None)


def original(books):
    # Retain the first binary decisions, including the default for an absent match.
    s = dict(closed(books[S]))
    residual = dict(closed(books[(-1, -4)])).get(15)
    stationary = 2 if residual == "012" else int(
        any(s.get(j) in ("2", "01") for j in range(13, 17)))
    extra = dict(closed(books[(-3, 1)])).get(16)
    right = dict(closed(books[(4, 0)]))
    return (stationary, signal(books[M], 15), int(extra == "012"),
            int(right.get(6) == "012"), int(right.get(12) == "0"), int(right.get(15) == "0"))


def split(state):
    """Three disjoint regions after the finite interaction, for this table only."""
    parts = [Counter() for _ in range(3)]
    for (x, y), v in state.items():
        if x >= 4:
            i = 2
            assert v < 0
        elif y >= 0:
            i = 1
            assert v > 0
        else:
            i = 0
            assert v > 0 and x >= -1
        parts[i][x, y] = v
    return parts


LOCAL = {(-1, -4), *LAB["INPUTS"], S, (1, -1)}


def five_sites(q):
    """Opening hand and stock at a,b,c,S,R for the two single inputs."""
    if q % 4 == 1:
        return ((1, 1), (2, 3), (0, 4), (0, 1), (2, 1))
    assert q % 4 == 2
    return ((0, 2), (0, 3), (0, 3), (2, 1), (0, 1))


def exterior(q, bits, turn):
    """Drive the five sites directly with arbitrary exterior arrivals."""
    a, b = LAB["INPUTS"]
    c, r = (1, -1), LAB["READER"]
    w = LAB["WITNESS"]
    # Chart doors in order, even a,b,c and odd S,r.
    doors = {a: (S, (-1, -1), (-2, -3)),
             b: ((1, -3), S, r),
             c: ((2, -1), (1, 0), S),
             S: (a, b, c),
             r: (w, (-1, -5), b)}
    hand, stock = {}, {}
    for x, (h, k) in zip(doors, five_sites(q), strict=True):
        hand[x], stock[x] = h, k
        assert tuple(LAB["send"](sum(x) % 3, x, j-LAB["first"](sum(x) % 3, x)[0])
                     for j in range(3)) == doors[x]
    hand[r] = (hand[r]+turn) % 3
    outside = []
    for t, senders in enumerate(((a, b, c), (S, r), (a, b, c))):
        for x in senders:
            assert 1 <= stock[x] <= 4
            while stock[x] > 1:
                dest = doors[x][hand[x]]
                hand[x] = (hand[x]+1) % 3
                stock[x] -= 1
                if dest in stock:
                    stock[dest] += 1
                else:
                    outside.append((t, x, dest))
        # Two possible payers of r, then two at a, one at b and two at c.
        # Common exterior arrivals after the third service can be added later.
        for x in ((r, r), (a, a, b, c, c), ())[t]:
            stock[x] += bits & 1
            bits >>= 1
    assert bits == 0
    return outside, hand, stock


def boundary_check():
    for q in range(128):
        if q % 4 not in (1, 2):
            continue
        f = LAB["frames"](q, -8)
        sites = (*LAB["INPUTS"], (1, -1), S, LAB["READER"])
        for x, pair in zip(sites, five_sites(q), strict=True):
            lane = sum(x) % 3
            h, c = LAB["first"](lane, x)
            old = f[lane-10][x]
            assert ((h+old) % 3, 1 if lane else 1+c+f[-8][x]-old) == pair
    for bits in range(128):
        assert exterior(1, bits, 0) == exterior(2, bits, 0)
        edge = (1, LAB["READER"], LAB["WITNESS"])
        assert edge in exterior(1, bits, 1)[0]
        assert edge not in exterior(2, bits, 1)[0]


def prove():
    boundary_check()
    for q in range(128):
        assert turned_flight(q) == [turned_gate(q)]*3
        f = LAB["frames"](q, 27)
        for t in range(-8, 28):
            for x in set(f[t]) | set(f[t-2]):
                _, n = LAB["first"](t, x)
                assert 0 <= n + f[t][x] - f[t-2][x] <= 3
        rest, g, extra, n, m, l = scatter(q)
        expected = {S: min(1, rest), (-1, -4): int(rest == 2),
                    M: g, (-3, 1): extra, (10, 0): -n, (6, 1): -m, (4, 0): -l}
        assert f[11] == Counter(expected)
        assert f[11].total() == f[-10].total()
        # At each phase the three regions separate or keep a fixed gap.
        for t in range(11, 20):
            state = Counter()
            for group, following in zip(split(f[t]), split(f[t+1]), strict=True):
                out = Counter()
                for x, b in group.items():
                    _, count = LAB["first"](t, x)
                    for j in range(abs(b)):
                        sign = 1 if b > 0 else -1
                        out[LAB["send"](t, x, count+sign*j-int(sign < 0))] += sign
                assert out == following
            for group, dx in zip(split(f[t]), (0, -3, 3), strict=True):
                for (x, y), v in group.items():
                    state[x+dx, y] = v
            assert state == f[t+8]
        if q % 4 == 1:
            assert f[-7] == LAB["frames"](q+1, -7)[-7]
        if q >= 124:
            assert f[11] == Counter({M: (q % 4).bit_count()})
    drive = LAB["frames"](124, 11)
    loaded = LAB["frames"](127, 11)
    rest = LAB["frames"](3, 11)
    assert all(loaded[t]-drive[t] == rest[t] for t in range(-10, 1))
    assert drive[-5][X] == loaded[-5][X] == 2
    assert drive[0][1, -1] == drive[4][1, -1] == -1
    assert loaded[0][1, -1] == loaded[4][1, -1] == 0
    assert drive[5] == Counter()
    assert loaded[11] == LAB["frames"](96, 11)[11] - Counter({(-3, 1): 1})


def outputs(books):
    """The earlier comparison. Every instrument must close the required group."""
    s = dict(closed(books[S]))
    assert max(s) >= 13
    residual = dict(closed(books[(-1, -4)]))[12]
    stationary = 2 if residual == "012" else int(s.get(13) in ("2", "01"))
    extra = dict(closed(books[(-3, 1)]))[16]
    right = dict(closed(books[(4, 0)]))
    last = dict(closed(books[(2, 1)]))[12]
    return (stationary, signal(books[M], 15), int(extra == "012"),
            int(right[6] == "012"), int(right[12] == "0"), int(last == "02"))


def turned_flight(q):
    """Compare actual cyclic issues to ordinary issues on a regular chart."""
    opening = LAB["frames"](q, -8)
    hand = opening[-10].copy()
    hand.update(opening[-9])
    hand[LAB["READER"]] += 1
    excess = opening[-8].copy()
    excess.subtract(opening[-10])
    dates = Counter()
    groups = []
    for t in range(-8, 28):
        incoming = Counter()
        changed = set(excess) | {x for x in hand if sum(x) % 3 == t % 2}
        for x in changed:
            _, c = LAB["first"](t, x)
            delta = excess[x]
            assert 0 <= c+delta <= 3
            for j in range(c+delta):
                incoming[LAB["send"](t, x, j+hand[x])] += 1
            for j in range(c):
                incoming[LAB["send"](t, x, j)] -= 1
            hand[x] = (hand[x]+delta) % 3
        if t % 2 == 0:
            for i, site in enumerate((M, N, P)):
                if t <= 10+8*i:
                    count = LAB["first"](t+1, site)[1]+incoming[site]
                    if t == 10+8*i:
                        assert dates[site] == 14+6*i
                        groups.append(count-1)
                    assert count >= 0
                    dates[site] += count
        excess = Counter({x: k for x, k in incoming.items() if k})
    return groups


def turned_gate(q):
    """Turned count equals ordinary count with r=AB and l replaced by l(1-B)."""
    a, b, l = q & 1, (q >> 1) & 1, (q >> 2) & 1
    return scatter((q & ~7) | (a*b) | ((l*(1-b)) << 2))[1]


def witness(books):
    return next(closed(books[LAB["WITNESS"]]))[1]


def changed_reader(test=False):
    stats = Counter()
    for (level, _, _, q, _, _), books in records(test, turn=True):
        preparation = prepare(books)
        assert preparation == q
        word = witness(books)
        assert word == ("12" if preparation & 2 else "012")
        stats[level, word] += 1
        g = turned_gate(preparation)
        for x, credit in zip((M, N, P), (15, 21, 27), strict=True):
            actual = signal(books[x], credit)
            stats[level, x] += int(actual == g)
            if level == 202 or x == M:
                assert actual == g
        if q % 4 == 2 and g != turned_gate(q-1):
            stats[level, "distinct"] += 1
        if q >= 124:
            assert g == (0, 0, 1, 2)[q-124]
    return stats


def audit(test=False):
    stats = Counter()
    singles = {}
    for design, books in records(test):
        level, rot, desc, setting, anchor, short = design
        q = prepare(books)
        forecast = scatter(q)
        g = forecast[1]
        assert q == setting
        gates = (M, N, P)
        predicted = tuple(signal(books[x], c) for x, c in zip(gates, (15, 21, 27), strict=True))
        if anchor or short:
            assert q == 127
            for x, value in zip(gates, predicted, strict=True):
                stats[level, "pilot", x] += int(value == 2)
            stats[level, "pilots"] += 1
            continue
        stats[level, "cases"] += 1
        if not rot and not desc and q % 4 in (1, 2):
            assert witness(books) == "12"
            stats[level, "control"] += 1
        if q % 4 == 1:
            singles[level, rot, desc, q+1] = books
        if q % 4 == 2:
            first = singles.pop((level, rot, desc, q))
            assert first.keys() == books.keys()
            assert {x for x in books if first[x] != books[x]} == LOCAL
            stats[level, "swaps"] += 1
        assert outputs(books) == forecast
        if not test:
            old = original(books)
            stats[level, "old"] += int(old == forecast)
            stats[level, "old_rest"] += int(old[0] != forecast[0])
            stats[level, "old_l"] += int(old[5] != forecast[5])
            stats[level, "missing"] += int(15 not in dict(closed(books[(-1, -4)])))
        stats[level, "main", g] += 1
        for j, (x, value) in enumerate(zip(gates, predicted, strict=True)):
            stats[level, "agreed", x] += int(value == g)
            stats[level, "missing", x] += int(value is None)
            if value == g and g > 0 and (level == 202 or not j):
                # Match from the end of the first closed intake at S to
                # the last receipt of the predicted group at the remote gate.
                start = next(closed(books[S]))[0]
                assert READ["reaches"](books, S, start, x, 15+6*j+g)
                stats[level, "paths", x] += 1
        if q >= 124:
            assert g == (q % 4).bit_count()
            assert dict(closed(books[X]))[4] == "012"
            assert signal(books[Y], 9) == 1+int(q != 124)
            for x, end in zip(gates, (17, 23, 29), strict=True):
                word = dict(closed(books[x]))[end]
                stats[level, "end", x] += int(
                    word == "12" if not g else len(word) == 1 if g == 1 else word == "012")
            if q == 127:
                assert list(READ["READ"]["groups"](books[S]))[:6] == [
                    "12", "0", "12", "0", "1", "02"]
        if q == 3:
            assert list(READ["READ"]["groups"](books[S]))[:6] == ["12", "0"] * 3
        if q in (96, 99):
            assert g == 2
    assert not singles
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    prove()
    for test in (False, True):
        print("one turn", test, changed_reader(test))
        for key, n in sorted(audit(test).items()):
            print("later" if test else "initial", key, n)
