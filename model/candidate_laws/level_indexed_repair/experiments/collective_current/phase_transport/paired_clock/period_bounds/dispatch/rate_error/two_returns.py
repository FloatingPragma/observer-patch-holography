"""Project all paths onto two observers and check rival timings of the same echoes."""
from collections import Counter, defaultdict
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[5] / ("particle_identification/joint/field_probe_x/reversible_command/"
                          "continuation/lattice/same_clock/peer/two_returns")
SOURCE = run_path(str(LAB / "read.py"))


def match(chart, books):
    """Pair issues and receipts by contact and ordinal, including the outer readers."""
    sent, paid = {}, {}
    receipts = defaultdict(list)
    for u, word in books.items():
        counts = Counter()
        for i, c in enumerate(word, 1):
            v = chart[u][int(c >= 3)][c % 3]
            counts[c] += 1
            if c >= 3:
                paid[v, u, counts[c]] = u, i
                receipts[u].append(i)
            elif v >= 0:
                sent[u, v, counts[c]] = u, i
    assert sent.keys() == paid.keys()
    return {x: paid[key] for key, x in sent.items()}, receipts


def project(books, sent, readers):
    """At each event find the latest predecessor on each selected book."""
    incoming = {y: x for x, y in sent.items()}
    degree = {(u, i): int(i > 1) + int((u, i) in incoming)
              for u, word in books.items() for i in range(1, len(word) + 1)}
    todo = [x for x in degree if not degree[x]]
    latest = defaultdict(lambda: (0,) * len(readers))
    for x in todo:
        u, i = x
        z = list(map(max, latest[u, i-1], latest[incoming.get(x)]))
        if u in readers:
            z[readers.index(u)] = i
        latest[x] = z
        for y in ((u, i+1), sent.get(x)):
            if y in degree:
                degree[y] -= 1
                if not degree[y]:
                    todo.append(y)
    assert len(todo) == len(degree)
    return latest, incoming, todo


def turns(books, latest, incoming, pair, stop):
    """Check that direct payments generate the entire cross order up to stop."""
    p, h = pair
    count, anchor, cycles = {}, {}, {}
    direct = []
    for index, u in enumerate(pair):
        v = pair[1-index]
        i = r = last = 0
        for turn in range(1, stop+1):
            for issue in (False, True) if u == h else (True, False):
                if issue:
                    assert books[u][i:i+3] == bytes(range(3))
                    n = 3
                else:
                    n = 0
                    while books[u][i+n] >= 3:
                        n += 1
                    partner, = [k for k in range(1, n+1) if incoming[u, i+k][0] == v]
                for k in range(1, n+1):
                    x = u, i+k
                    if not issue:
                        r += 1
                        if k == partner:
                            payment = incoming[x]
                            direct.append((payment, x))
                            last = payment[1]
                    assert latest[x][1-index] == last
                    b = turn - int(issue and u == p)
                    count[x] = 60*b + r + (k if issue else 0) - 30*index
                    anchor[x] = 62*b + (1+k if issue else k-partner) - 35*index
                    cycles[x] = b - int(not issue)
                i += n
    assert len(direct) == 2*stop
    assert Counter((x[0], y[0]) for x, y in direct) == {(p, h): stop, (h, p): stop}
    return direct, cycles, count, anchor


def clocks(books, latest, incoming, pair):
    p, h = pair
    direct, cycles, count, anchor = turns(books, latest, incoming, pair, 88)

    def check(times):
        assert all(times[u, i-1] < times[u, i] for u, i in times if i > 1)
        return {x: times[y]-times[x] for x, y in direct}

    assert min(check(count).values()) > 0
    expected = 24 if p == 662994 else 23
    assert all(dt == (expected if u == p else 33) for (u, _), dt in check(anchor).items())
    rivals = [count, anchor]
    # Limiting clocks and two strict common clocks. Rows give T, phases and d.
    models = []
    for period, phases, d in ((2, (0, 0, 0, 1, 1, 1), 0), (2, (0, 0, 0, 2, 2, 2), 1),
                              (100, (0, 4, 8, 45, 53, 57), 1), (20, (0, 2, 4, 12, 14, 16), 3)):
        offset = phases[1 if p == 662994 else 2] + d - phases[4]
        times = {(u, i): b*period + phases[books[u][i-1]] + offset*int(u == h)
                 for (u, i), b in cycles.items()}
        models.append((period, phases, d, times))
        if period == 2:
            assert all(times[u, i-1] <= times[u, i] for u, i in times if i > 1)
            assert all(times[y]-times[x] == d for x, y in direct)
        else:
            assert set(check(times).values()) == {d}
            rivals.append(times)
    return rivals, models, len(direct)


def reports(lab, arm, tag, books, sent, receipts, incoming):
    """Follow the marked round trip using the next payment on each directed leg."""
    p, h, _, s, x, f, y = lab["sites"]
    mid, leaf = (s, x) if tag == "X" else (f, y)
    outward, back = lab["marks"][tag + arm]
    contact = last = 0
    for mark, (i, q) in enumerate(zip(receipts[h], back, strict=True), 1):
        caller = incoming[h, i][0]
        contact += int(caller == p)
        if 24 < contact <= 88 and q > last:
            assert caller == p
            start = receipts[h][outward[q-1]-1]
            route = [h, p, mid, leaf, mid, p, h]
            stops = [(h, start)]
            for u, v in zip(route, route[1:]):
                issue = next((u, j) for j in range(stops[-1][1]+1, len(books[u])+1)
                             if sent.get((u, j), (None,))[0] == v)
                stops.extend((issue, sent[issue]))
            assert stops[1] == (h, start+1)
            assert stops[6] == (leaf, receipts[leaf][q-1]) and stops[-1] == (h, i)
            yield contact, mark-outward[q-1], (*stops[:3], *stops[-2:]), stops[6]
        last = q


def extend(todo, times, sent, incoming, d, strict):
    """Construct dates at every operation. One period has an integral subdivision."""
    unit = len(todo) + 1
    flight = max(d * unit, int(strict))
    early = min(times.values())*unit - len(todo)*max(flight, 1)
    dates = {}
    for x in todo:
        u, i = x
        legal = max(dates.get((u, i-1), early) + strict,
                    dates.get(incoming.get(x), early) + flight)
        dates[x] = times[x]*unit if x in times else legal
    assert all(dates[b]-dates[a] >= flight for a, b in sent.items())
    assert all(dates[u, i]-dates[u, i-1] >= strict for u, i in todo if i > 1)


def rates(latest, slow, fast):
    """Eliminate the free offset from all inequalities between the reported marks."""
    for events, step in ((slow, 8), (fast, 4)):
        assert len(events)*step == 64
        for (a, (_, i)), (b, (_, j)) in zip(events, events[1:]):
            assert b-a == step and j-i == 6
    # With Y's period one, a slow date is i*R and a fast date is o+j.
    lower, upper = [], []
    for i, (_, x) in enumerate(slow):
        for j, (_, y) in enumerate(fast):
            if latest[y][2] >= x[1]:
                lower.append((i, j))
            if latest[x][3] >= y[1]:
                upper.append((i, j))
    bounds = [[], []]
    for i, j in lower:
        for k, l in upper:
            # i*R-j < o < k*R-l
            if i == k:
                assert l < j
            else:
                bounds[int(i > k)].append(Fraction(l-j, k-i))
    lo, hi = max(bounds[0]), min(bounds[1])
    assert lo < 2 < hi
    return lo, hi


def check():
    reference = SOURCE["check"]()
    raw = decompress((LAB / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SOURCE["DIGEST"]
    direct = 0
    widths = Counter()
    examples, intervals = {}, {}
    for lab in json.loads(raw):
        p, h, _, _, x, f, y = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        for arm in ("free", "F", "Y"):
            books = {int(u): bytes.fromhex(w) for u, w in lab["runs"][arm]["words"].items()}
            sent, receipts = match(chart, books)
            assert len(sent) == reference[p, arm][-1]
            latest, incoming, todo = project(books, sent, (p, h, x, y))
            rivals, models, n = clocks(books, latest, incoming, (p, h))
            leaves = {x: [], y: []}
            direct += n
            if p == 662994:
                for j, i in ((3, 1), (18, 7)):
                    s = lab["sites"][3]
                    assert books[p][j-1:j+1] == bytes((2, 3))
                    assert sent[p, j] == (s, i) and sent[s, i+1] == (p, j+1)
                assert sent[p, 1] == (f, 1) and sent[f, 12] == (p, 15)
                for word, expected in ((books[p][:15], (0, 2, 5)), (books[f][:12], (4, 4, 2))):
                    wraps = sum(a >= b for a, b in zip(word, word[1:]))
                    assert (word[0], wraps, word[-1]) == expected
            for tag in "XY":
                for k, width, marks, leaf in reports(lab, arm, tag, books, sent, receipts, incoming):
                    leaves[leaf[0]].append((k, leaf))
                    for period, phases, _, times in models:
                        times[leaf] = (k-3)*period + phases[4]
                    widths[width] += 1
                    gaps = [tuple(t[b]-t[a] for a, b in zip(marks, marks[1:])) for t in rivals]
                    assert gaps[2][1:] == (1, 251, 1) and gaps[3][1:] == (3, 48, 3)
                    if (p, arm, tag) == (662994, "free", "X") and k in (31, 39):
                        examples[k] = tuple(i for _, i in marks), gaps[:2]
                        assert books[p][5:156] == books[p][46:197] and books[p][4] != books[p][45]
                        a, b = books[h][137:150], books[h][178:192]
                        assert Counter(b) == Counter(a) + Counter({5: 1})
                        assert sum(c < 3 for c in a) == 8
            intervals[p, arm] = rates(latest, leaves[x], leaves[y])
            if (p, arm) == (1728332, "Y"):
                assert latest[y, 47][2] >= 21 and latest[x, 63][3] >= 125
                assert latest[x, 21][3] >= 41 and latest[y, 131][2] >= 63
            if (p, arm) == (662994, "free"):
                assert latest[y, 99][2] >= 46 and latest[x, 63][3] >= 120
                assert books[x][:63] == books[y][54:117]
            for period, _, d, times in models:
                extend(todo, times, sent, incoming, d, strict=period > 2)
    assert intervals[662994, "F"] == (Fraction(13, 7), Fraction(13, 6))
    assert intervals[1728332, "Y"] == (Fraction(13, 7), Fraction(15, 7))
    assert max(a for a, b in intervals.values()) == Fraction(13, 7)
    assert min(b for a, b in intervals.values()) == Fraction(15, 7)
    assert examples == {
        31: ((136, 137, 143, 156, 150), [(1, 33, 127, 24)]*2),
        39: ((177, 178, 184, 197, 192), [(1, 33, 127, 25), (2, 33, 127, 24)]),
    }
    assert set(widths) == {5, 6, 7} and sum(widths.values()) == 144
    return direct, dict(widths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
