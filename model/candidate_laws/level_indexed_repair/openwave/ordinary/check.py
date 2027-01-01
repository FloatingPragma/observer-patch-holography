"""Match bilateral payments on ordinary, unmodified stock-four releases."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

LAW = Path(__file__).resolve().parents[2]
SOURCE = LAW / "experiments/collective_current/phase_transport/radiated_phase/ordinary"
GRID = run_path(str(SOURCE / "read.py"))["GRID"]
X, P, D, C = 65180, 65157, 65171, 65183
HIGH, LOW = "345201", "324501"
SWING = (HIGH, LOW) * 4
PILOT = {1481: "234501", 1488: "203451"}
SIDE = {1481: ("0513452", "01342"), 1488: ("03512345", "0124")}


def archive(filename, digest):
    raw = (SOURCE / filename).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(decompress(raw))


class Book:
    def __init__(self, site, raw):
        self.near = [GRID["door"](202, site, i)[0] for i in range(3)]
        assert all(not GRID["drains"](202, v) for v in self.near)
        self.priority = sorted(self.near)
        entries = bytes.fromhex(raw)
        assert all(x < 6 for x in entries)  # No payload bits on these records.
        self.word = "".join(map(str, entries))
        self.at = [[] for _ in range(6)]
        credit = 0
        self.date = []
        for i, x in enumerate(entries):
            self.at[x].append(i)
            credit += x >= 3
            self.date.append(credit)
            assert self.balance(i + 1) >= 1
        doors = [x for x in entries if x < 3]
        assert all(b == (a + 1) % 3 for a, b in pairwise(doors))

    def balance(self, i):
        # Before entry i. Opening four plus credits minus issues.
        return 4 + 2 * (self.date[i - 1] if i else 0) - i

    def blocks(self, slot):
        return tuple(self.word[i:j] for i, j in pairwise(self.at[slot]))


def read(row, shift=0):
    assert not row["payments"]
    books = {u: Book(u + shift, row["books"][str(u + shift)]) for u in (X, P, D, C)}
    for a, b, door, inlet in (
        (X, P, 0, 5),
        (X, D, 2, 5),
        (X, C, 1, 5),
        (P, X, 2, 3),
        (D, X, 0, 4),
        (C, X, 1, 5),
    ):
        assert books[a].near[door] == b + shift
        assert books[b].priority[inlet - 3] == a + shift
        # Match the nth issue to the nth receipt on this directed link.
        assert len(books[a].at[door]) == len(books[b].at[inlet])
    return books[X], books[P], books[D]


def cue(d):
    a, b = d.blocks(0)[741:743]  # Issues 742, 743 through just before 744.
    return (a.count("5"), b.count("5"), sum(z >= "3" for z in a + b)) == (2, 0, 6)


def matches(x, p, i):
    return tuple(x[i : i + 8]) in (SWING, (LOW, HIGH) * 4), len(set(p[i : i + 8])) == 1


def witness(seed, x, p, d, memory):
    assert x.blocks(3)[745:753] == SWING
    assert p.blocks(2)[745:753] == (PILOT[seed],) * 8
    assert d.blocks(0)[743:751] == SIDE[seed] * 4
    assert x.blocks(3)[753] == HIGH
    assert (x.blocks(3)[754] == LOW) == (seed == 1488)
    assert p.blocks(2)[753] != PILOT[seed]

    def dates(book, slot, first):
        return [book.date[i] for i in book.at[slot][first - 1 : first + 8]]

    dx = dates(d, 0, 744)
    xd = dates(x, 2, 746)
    at_x = dates(x, 4, 744)
    at_d = dates(d, 5, 746)
    assert dx[0] == (2229 if seed == 1481 else 2228)
    assert [v - u for u, v in pairwise(dx)] == ([4, 2] if seed == 1481 else [5, 1]) * 4
    assert [v - u for u, v in pairwise(xd)] == [1, 5] * 4
    assert at_x == [2236 + 3 * j for j in range(9)]
    assert at_d == [2230 + 3 * j for j in range(9)]

    for j in range(8):
        high = j % 2 == 0
        start, end = x.at[3][745 + j : 747 + j]
        assert x.date[start] == 2235 + 3 * j and x.balance(start) == 1
        # Direct the echo independently at each endpoint from book order.
        sent, received = d.at[0][743 + j], d.at[5][745 + j]
        heard, answered = x.at[4][743 + j], x.at[2][745 + j]
        assert (sent < received) == (heard < answered) == high
        assert start < min(heard, answered) < max(heard, answered) < end
        assert start < x.at[5][746 + j] < end
        # X pays D first. The later two jobs cost extra if attempted
        # before fresh receipts in the low phase.
        assert x.balance(answered) == (4 if high else 2)
        assert x.word[answered : answered + 3] == ("201" if high else "245")
        assert start < x.at[0][746 + j] < end
        issue, nxt = p.at[2][745 + j : 747 + j]
        assert issue < p.at[5][746 + j] < nxt
        assert p.date[issue] == (2234 if seed == 1481 else 2235) + 3 * j

    # A fixed tick rule in sixths of a unit. Each input ends with a receipt.
    # D reads only four locally available slots. P and X use six throughout.
    rule = {"0134": 12, "1345": 9, "2013": 9, "0124": 6, "2403": 6, "2345": 18}
    rule.update(dict.fromkeys(("4205", "0513", "5134", "4035", "5123", "1234"), 2))
    receipts = [i for i, v in enumerate(d.word) if v >= "3"]
    inputs = [d.word[i - 3 : i + 1] for i in receipts[dx[0] - 1 : dx[0] + 23]]
    assert inputs[4 if seed == 1481 else 5][-3:] == "345"
    dd = (12, 2, 2, 2, 9, 9) if seed == 1481 else (6, 6, 2, 2, 2, 18)
    assert tuple(rule[s] for s in inputs) == dd * 4
    assert sum(dd) == 36
    assert max(dd) == (6 if seed == 1481 else 9) * min(dd)

    def side_time(credit):
        n, r = divmod(credit - dx[0], 6)
        return -3 + 36 * n + sum(dd[:r])

    px = dates(p, 2, 746)
    xp = dates(x, 0, 747)
    x_in = dates(x, 3, 746)
    p_in = dates(p, 5, 747)
    for j in range(9):
        assert 6 * (at_x[j] - 2236) - side_time(dx[j]) == 3
        assert side_time(at_d[j]) - 6 * (xd[j] - 2236) == 3
        assert 6 * (x_in[j] - 2236) - (-9 + 6 * (px[j] - px[0])) == 3
        # At the first mark after the selected window, the same clock
        # dates the return before the sending credit. Keep this failure.
        gap = -9 + 6 * (p_in[j] - px[0]) - 6 * (xp[j] - 2236)
        assert gap == (3 if j < 8 else -3)

    extension(seed, x, p, d, rule, memory)


def extension(seed, x, p, d, rule, memory):
    """Use the same suffix functions for nine blocks and the closing P mark."""

    def suffixes(book):
        return {
            book.date[i]: book.word[i - 56 : i + 1]
            for i, v in enumerate(book.word)
            if i >= 56 and v >= "3"
        }

    xs, ps, ds = map(suffixes, (x, p, d))
    p0 = 2234 if seed == 1481 else 2235
    d0 = 2229 if seed == 1481 else 2228

    # Dates in sixths. Rules read only the suffix at the initial receipt.
    def dates(base, final, start, tick):
        t = {base: start}
        for i in range(base, final):
            t[i + 1] = t[i] + tick(i)
        return t

    special = "124501345201324501345201324501345201324501345201324501345"
    assert len(special) == 57
    xt = dates(2235, 2262, -6, lambda i: 12 if xs[i] == special else 6)
    pt = dates(p0, 2261, -9, lambda i: 12 if ps[i][-4:] in {"0124", "1204"} else 6)
    dt = dates(d0, 2254, -3, lambda i: rule[ds[i][-4:]])
    assert [i for i in range(2235, 2262) if xt[i + 1] - xt[i] != 6] == (
        [2261] if seed == 1481 else []
    )
    assert [i for i in range(p0, 2261) if pt[i + 1] - pt[i] != 6] == [
        2259 if seed == 1481 else 2260
    ]

    def contact(u, slot, i):
        return u.date[u.at[slot][i - 1]]

    def check_links(tx, tp, td, delay):
        for j in range(10):
            assert tx[contact(x, 3, 746 + j)] - tp[contact(p, 2, 746 + j)] == delay
            if j == 9:
                break
            assert tp[contact(p, 5, 747 + j)] - tx[contact(x, 0, 747 + j)] == delay
            assert tx[contact(x, 4, 744 + j)] - td[contact(d, 0, 744 + j)] == delay
            assert td[contact(d, 5, 746 + j)] - tx[contact(x, 2, 746 + j)] == delay

    check_links(xt, pt, dt, 3)

    # Even with trial-specific offsets the immediately preceding echo fixes
    # their sum at X's tick 2258. Its last 51 slots coincide across trials.
    assert contact(x, 0, 754) == 2258 and contact(x, 3, 754) == 2259
    assert contact(p, 5, 754) == contact(p, 2, 754)
    assert p.at[5][753] < p.at[2][753]
    assert memory.setdefault("anchor", xs[2258])[-51:] == xs[2258][-51:]
    if seed == 1488:
        assert memory["anchor"][-52:] != xs[2258][-52:]

    # A 52-entry rule when each trial may have different constant offsets.
    # Assign dates and reject any two identical inputs with unequal ticks,
    # including across trials. This joint dictionary defines a local rule.
    if seed == 1488:
        for times in (xt, pt, dt):
            for i in times:
                times[i] *= 2
    else:
        for i in (2260, 2261, 2262):
            xt[i] += 6 * min(i - 2259, 2)
        for i in (2260, 2261):
            pt[i] += 12
        for i in (2253, 2254):
            dt[i] += 6 * (i - 2252)
    for label, inputs, times in (("X", xs, xt), ("P", ps, pt), ("D", ds, dt)):
        for u, v in pairwise(times):
            length = times[v] - times[u]
            assert v == u + 1 and length > 0
            assert memory.setdefault((label, inputs[u][-52:]), length) == length
    check_links(xt, pt, dt, 3 if seed == 1481 else 6)

    assert contact(x, 0, 755) == 2261 and contact(x, 3, 755) == 2262
    assert contact(p, 5, 755) == (2260 if seed == 1481 else 2261)
    assert contact(p, 2, 755) == 2261 and p.at[5][754] < p.at[2][754]
    assert xs[2261][-56:] == special[-56:] and (xs[2261] == special) == (seed == 1481)
    print(seed, "37 deliveries including P mark 755, shared suffix length 56")


def main():
    rows = archive(
        "ordinary.json.gz",
        "2a2bdcfc58a20fddfdff7927a083a44f0227015d4188b37df5b604c0e73c4ae4",
    )
    assert sorted(map(int, rows)) == list(range(1477, 1493))
    memory = {}
    totals, hits, calls = Counter(), [], []
    for seed in range(1477, 1493):
        x, p, d = read(rows[str(seed)]["banks"]["blank"])
        xb, pb = x.blocks(3), p.blocks(2)
        assert len(xb) == len(pb) >= 753
        if cue(d):
            calls.append(seed)
        for i in range(len(xb) - 7):
            flags = matches(xb, pb, i)
            totals[flags] += 1
            if all(flags):
                hits.append((seed, i + 1))
                witness(seed, x, p, d, memory)
        if seed == 1478:
            assert pb[:8] == (PILOT[1488],) * 8 and xb[:8] == (HIGH,) * 8
    assert hits == [(1481, 746), (1488, 746)] and calls == [1481, 1488]
    assert totals == {
        (True, True): 2,
        (True, False): 5,
        (False, True): 11954,
        (False, False): 2997,
    }
    print("Original", totals.total(), "windows. Both tests:", hits)

    other = archive(
        "independent_region/books.json.gz",
        "7083c756bde64fee6d60a44e6522da3f01f34cc3cb5a15e4c9ed65c5e7b62f74",
    )
    assert other["geometry"]["shift"] == 65536
    calls = []
    for seed in range(1477, 1485):  # Second region's original eight openings.
        x, p, d = read(other["ordinary"][str(seed)]["arms"]["blank"], 131072)
        xb, pb = x.blocks(3), p.blocks(2)
        assert len(xb) == len(pb) >= 753
        assert not all(matches(xb, pb, 745))
        if cue(d):
            calls.append(seed)
    assert calls == [1479]
    print("Translated region at mark 746. No joint hits. False cue:", calls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
