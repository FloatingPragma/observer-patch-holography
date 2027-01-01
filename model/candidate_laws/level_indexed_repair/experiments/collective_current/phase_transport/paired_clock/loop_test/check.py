"""Measure two six-sided circuits using local entries and ticket matches only."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "circuit.py"))
A = LAB["A"]
step = LAB["LAB"]["step"]
MASKS = (19, 22, 25, 28)


def loops():
    first = min(step(A, j) for j in range(3))

    def walk(path):
        if len(path) == 6:
            if any(step(path[-1], j) == A for j in range(3)):
                yield path
        else:
            for j in range(3):
                y = step(path[-1], j)
                if y not in path:
                    yield from walk(path + (y,))

    cycles = sorted(walk((A, first)))
    assert len(cycles) == 2
    return cycles


def graph(books):
    out, inc = defaultdict(list), defaultdict(list)
    sends, receipts = {}, {}

    def link(x, y):
        out[x].append(y)
        inc[y].append(x)

    for x, word in books.items():
        c = Counter()
        for i, op in enumerate(word):
            if i:
                link((x, i - 1), (x, i))
            y = step(x, op % 3)
            if y not in books:
                continue
            c[op] += 1
            if op < 3:
                sends[x, y, c[op]] = x, i
            else:
                receipts[y, x, c[op]] = x, i
    assert sends.keys() == receipts.keys()
    for ticket, issue in sends.items():
        link(issue, receipts[ticket])
    return out, inc, sends, receipts


def closure(edges, origin):
    positions = [origin]
    seen = {origin}
    for x in positions:
        for y in edges[x]:
            if y not in seen:
                seen.add(y)
                positions.append(y)
    return seen


def at_cuts(books, cuts):
    """Count whole transfers in the causal order witnessed inside the panel."""
    out, inc, sends, receipts = graph(books)
    forward = [closure(out, (A, j)) for j in cuts]
    backward = [closure(inc, (A, j - 1)) for j in cuts]
    rows = {}
    for loop in loops():
        legs = list(zip(loop, loop[1:] + loop[:1]))
        sign = {leg: 1 for leg in legs}
        sign.update({leg[::-1]: -1 for leg in legs})
        pay = [(k, v, receipts[k]) for k, v in sends.items() if k[:2] in sign]
        for width in (2, 4):
            turns = []
            support = []
            for f, b in zip(forward, backward[width:]):
                tickets = [
                    k[:2] for k, issue, receipt in pay if issue in f and receipt in b
                ]
                turns.append(sum(sign[k] for k in tickets))
                support.append(
                    (len(tickets), len(set(tuple(sorted(p)) for p in tickets)))
                )
            rows[loop, width] = (turns, support)
    return rows


def read(books):
    marks = [i for i, x in enumerate(books[A]) if x >= 3]
    assert len(marks) >= 27
    cuts = [marks[k - 1] + 1 for k in range(3, 28, 3)]
    assert all(books[A][j] < 3 for j in cuts)
    result = at_cuts(books, cuts)
    # Reverse the recorded order and the *same* marked gaps. This checks
    # parity of the reading, not that repair can realise the reversed book.
    opp = {x: tuple((op + 3) % 6 for op in reversed(word)) for x, word in books.items()}
    reverse = at_cuts(opp, [len(books[A]) - j for j in reversed(cuts)])
    for key, (turns, support) in result.items():
        assert reverse[key] == ([-n for n in reversed(turns)], support[::-1])
    return result


def predict(books):
    """Stop reading at A's first issue after credit six. Return squares at starts 3 through 21."""
    flags = {}
    for t, group in LAB["BOOK"]["closed"](books[A]):
        if t in (3, 6):
            flags[t] = 1 if group == "012" else -1
        if t >= 6:
            break
    x, y = flags[6], flags[3]
    rows = []
    for _ in range(7):
        rows.append(((3 + y - x + x * y) // 4, (1 - x) // 2))
        x, y = -y, x
    return rows


def moment(samples, lag):
    """Exact centered matrix for uniform selection from four preparations."""
    now = [a[0] for a in samples]
    later = [a[lag] for a in samples]
    assert Counter(now) == Counter(later)

    def entry(i, j):
        return F(sum(a[i] * b[j] for a, b in zip(now, later)), 4) - F(
            sum(a[i] for a in now) * sum(b[j] for b in later), 16
        )

    return tuple(tuple(entry(i, j) for j in range(2)) for i in range(2))


def positive(m):
    (a, b), (c, d) = m
    return b == c and min(a, d) >= 0 and a * d >= b * c


def diff(m, n):
    return tuple(tuple(x - y for x, y in zip(a, b)) for a, b in zip(m, n))


def matrices(samples):
    """Disjoint blocks. The first matrix is the no-gap reflection at the common cut."""
    assert all(len(x) == 7 for x in samples)
    for size in range(1, 8):
        # Test all available translates of the entire block, rather than its mean alone.
        for j in range(8 - size):
            assert Counter(x[:size] for x in samples) == Counter(
                x[j : j + size] for x in samples
            )
    c = [moment(samples, j) for j in (2, 4, 6)]
    assert c[0] == c[2] == ((F(-1, 16), F(-1, 8)), (F(-1, 8), F(-1, 4)))
    assert c[1] == ((F(3, 16), F(1, 8)), (F(1, 8), F(1, 4)))
    assert not positive(c[0]) and positive(c[1]) and not positive(diff(c[0], c[1]))
    assert [c[0][i][i] * c[2][i][i] - c[1][i][i] ** 2 for i in range(2)] == [
        F(-1, 32),
        0,
    ]
    # A nine-credit separation puts three credits of clearance between windows.
    mixed = moment(samples, 3)
    assert (mixed[0][1], mixed[1][0]) == (F(-1, 8), F(1, 8))
    # Every adjacent pair starting six credits apart is complementary at the second loop.
    assert all(s[j][1] + s[j + 2][1] == 1 for s in samples for j in range(5))
    return c, mixed


def controls():
    # Two positive modes, weights (1,1) and (1,-1), one block gaps 1/2 and 1/4.
    def m(k):
        p, q = F(1, 2) ** k, F(1, 4) ** k
        return ((p + q, p - q), (p - q, p + q))

    assert all(positive(m(j)) and positive(diff(m(j), m(j + 1))) for j in range(3))
    assert m(0)[0][0] * m(2)[0][0] > m(1)[0][0] ** 2
    # A stationary oscillation alternates sign between disjoint blocks.
    osc = [tuple((int((r + j) % 4 < 2),) * 2 for j in range(7)) for r in range(4)]
    assert not positive(moment(osc, 2)) and positive(moment(osc, 4))


def compare(panel):
    loops0 = loops()
    assert set(panel) == set(MASKS) | {16}
    actual = {}
    counts = Counter()
    for q, books in panel.items():
        assert len(books) == 85
        cut = next(
            j
            for j, op in enumerate(books[A])
            if op < 3 and sum(k >= 3 for k in books[A][:j]) == 6
        )
        forecast = predict({A: books[A][: cut + 1]})
        turns = read(books)
        for width in (2, 4):
            left, right = [turns[loop, width] for loop in loops0]
            row = tuple((x * x, y * y) for x, y in zip(left[0], right[0], strict=True))
            actual[q, width] = row
            assert all(n == 6 for _, n in left[1])
            if width == 4:
                assert all(n == 6 for _, n in right[1]) and row[0] == row[-1]
            if q == 16:
                assert not any(x or y for x, y in row)
                if width == 2:
                    assert any(x or y for x, y in forecast[2:])
            elif width == 2:
                for i, x in enumerate(row[2:], 2):
                    counts["targets"] += 1
                    counts["first"] += forecast[i][0] == x[0]
                    counts["second"] += forecast[i][1] == x[1]
                    counts["shift misses first"] += forecast[i - 1][0] != x[0]
                assert list(row) == forecast
                assert all(15 <= n <= 23 for n, _ in left[1])
                assert all(n in (4, 6) for _, n in right[1])
    samples = [actual[q, 2] for q in MASKS]
    assert counts == {
        "targets": 20,
        "first": 20,
        "second": 20,
        "shift misses first": 10,
    }
    assert actual[19, 4] == ((4, 1), (1, 4), (4, 0), (0, 1), (4, 1))
    print("Forecast", dict(counts))
    print("C(6), C(12), C(18) and mixed C(9)", matrices(samples))
    return actual


def held():
    """Read two further chart rotations without fitting a new measurement."""
    raw = gzip.decompress((HERE.parent / "return_phase" / "held.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "01ebbf129eea8b563366bc9f6cb8a577b1c8b8e2a5f431420c52995f32765749"
    )
    panels = {(0, True): {}, (2, False): {}}
    decode = LAB["BOOK"]["READ"]["READ"]["decode"]
    for (level, rot, desc, j, q), logs, _, _ in json.loads(raw):
        if level != 202 or q not in MASKS + (16,):
            continue
        assert j == 4 and q not in panels[rot, desc]
        _, sites, keep, _, offset = LAB["LAB"]["panel"](level, rot, False)
        books = {}
        for x, word in zip(keep, logs, strict=True):
            h = sites[x]
            ops = bytes(b & 7 for b in bytes.fromhex(word))
            books[x] = tuple(decode(h, offset[h], desc, ops.hex()))
        panels[rot, desc][q] = books
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    controls()
    panel = {
        d[-1]: b
        for d, b, _ in LAB["records"](True)
        if d[0] == 202 and d[-1] in MASKS + (16,)
    }
    base = compare(panel)
    for key, panel in held().items():
        print("Held orientation and descending priority", key)
        assert compare(panel) == base
