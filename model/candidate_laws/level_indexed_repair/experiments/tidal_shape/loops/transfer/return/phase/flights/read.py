"""Test a second exchange during 46's wait. No simulator dates are used."""

from fractions import Fraction
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOOPS = HERE.parents[3]
F = run_path(str(LOOPS.parents[2] / "openRSI/switch/fixed_legs.py"))
R = F["R"]
S = run_path(str(LOOPS / "source.py"))


def read(path):
    return json.loads(decompress(path.read_bytes()))


def panel(label):
    # Replay the purchase on the archived opening. Compare all three registrations.
    key = S["A"]
    row = read(LOOPS / "source.json.gz")[key]
    original = read(HERE.parents[1] / "returns.json.gz")[key]["1-" + label]
    pair = read(HERE.parent / "phase.json.gz")["pair"][key][label]
    assert pair == dict(original, front=pair["front"])
    grants = {int(k): n for k, n in row["collar"]["grants"].items()}
    for a, b in ((46, 14), tuple(map(int, label.split("-")))):
        grants[a] -= 1
        grants[b] += 1
    roster = {int(k): v for k, v in row["roster"].items()}
    for k, (doors, order, start) in original["extra"].items():
        roster[int(k)] = (doors, order)
        row["start"][k] = start
    opening = {k: row["start"][k][2:] for k in original["words"]}
    books = S["settle"](roster, row["sink"], dict(original, opening=opening), grants)
    words = {u: S["answer"](u, b, roster) for u, b in books.items()}
    return (
        R["read"]((words, row)),
        row["start"],
        (original["front"], *pair["front"].values()),
    )


def verify(data, dates, start, copies):
    """Recheck every local order, matched leg and delivered post-opening mark."""
    F["verify"](data, dates, F["STRICT"])
    words, prior, _, _ = data
    order = sorted(prior, key=dates.get)
    assert len(order) == sum(map(len, words.values()))
    total = 0
    for copy in copies:
        src, dst = map(int, copy)
        for a, b in ((src, dst), (dst, src)):
            seen = {}
            for e in order:
                u, i = e
                m = max((seen[p] for p in prior[e]), default=0)
                seen[e] = m + int(u == a and words[u][i][0])
            marks = copy[str(b)]
            base = start[str(a)][0]
            assert [max(0, m - base) for m in marks] == [
                seen[b, i] for i, (inc, _) in enumerate(words[b]) if inc
            ]
            total += len(marks)
    return total


def exchange(words, owner, n):
    """Arrival of issue n at 31 and first subsequent issue to 46."""
    a = [i for i, item in enumerate(words[31]) if item == (1, 46)][n - 1]
    b = words[31].index((0, 46), a + 1)
    assert (1, 46) not in words[31][a + 1 : b]
    reply = words[31][: b + 1].count((0, 46))
    end = [i for i, item in enumerate(words[46]) if item == (1, 31)][reply - 1]
    launch = owner[31, a]
    assert words[46][: launch[1] + 1].count((0, 31)) == n
    assert owner[46, end] == (31, b)
    return reply, ((31, a), (31, b), launch, (46, end))


def exclude(words, pairs, first):
    def interval(a, b):
        return words[a[0]][a[1] + 1 : b[1] + 1]

    (x, y), (z, t) = [(interval(a, b), interval(c, d)) for a, b, c, d in pairs[:2]]
    if first:
        assert x == z and y == ((1, 27), (0, 27), (1, 31))
        assert t == y[:2] + ((1, 27),) + y[2:]
    else:
        assert y == t and x == ((0, 14), (1, 14), (0, 46))
        assert z == ((1, 50), (0, 50)) + x
    return [(sum(i for i, _ in w), sum(i for i, _ in r)) for w, r in ((x, y), (z, t))]


def test_dates(dates, pairs, receipt, first):
    # Reserve the last round-trip span at 46 until after fitting the first two.
    (u, x), (v, y) = [
        (dates[b] - dates[a], dates[d] - dates[c]) for a, b, c, d in pairs[:2]
    ]
    assert [(u, x), (v, y)] == ([(18, 20), (56, 58)] if first else [(11, 13), (22, 24)])
    rate = Fraction(y - x, v - u)
    flight = x - rate * u
    assert (rate, flight) == (1, 2)
    a, b, c, d = pairs[2]
    w = dates[b] - dates[a]
    prediction = flight + rate * w
    span = dates[d] - dates[receipt[46, 189]]
    assert (w, prediction, span) == ((1, 3, 4) if first else (9, 11, 12))
    assert prediction == dates[d] - dates[c]
    assert span - prediction == dates[c] - dates[receipt[46, 189]] == 1


def check():
    outcomes = []
    for first, label in ((True, "31-50"), (False, "50-31")):
        data, start, copies = panel(label)
        words, _, _, receipt = data
        owner, arcs, graph = F["payments"](data)
        replies, pairs = zip(*(exchange(words, owner, n) for n in (33, 34, 37)))
        assert replies == (34, 35, 37 if first else 38)
        a, b, c, d = pairs[2]
        assert a == receipt[31, 204 if first else 203]
        assert b == (31, receipt[31, 204 if first else 205][1] + 1)
        if not first:
            assert owner[receipt[46, 187]] == (31, a[1] - 1)
            assert words[31][: a[1]].count((0, 46)) == 37
        assert c == (46, receipt[46, 189][1] + 1)
        assert d == receipt[46, 190] == (46, c[1] + 1)
        counts = exclude(words, pairs, first)
        assert counts == ([(1, 2), (1, 3)] if first else [(1, 1), (2, 1)])
        begin = receipt[46, 188 if first else 189]
        end = owner[receipt[27, 209]]
        assert words[46][begin[1]] == (1, 27) and owner[begin][0] == 27
        assert words[46][end[1]] == (0, 27) and end[0] == 46
        assert words[46][: begin[1] + 1].count((1, 27)) == 37
        assert words[46][: end[1] + 1].count((0, 27)) == 37
        assert end == (46, d[1] + 1)
        base = F["construct"](data, owner, arcs, F["visit_order"](graph), F["STRICT"])
        assert len(base) == (9899 if first else 9887)
        # Keep the second preparation fixed. Move just the incoming payment
        # in the first preparation, keeping its issue-to-receipt duration.
        pivot = owner[begin] if first else end
        future = R["reached"](graph, pivot)
        dates = {e: t + 40 * (owner[e] in future) for e, t in base.items()}
        alternate = {
            e: t - 40 * (first and owner[e] == pivot) for e, t in dates.items()
        }
        changed = {e for e in dates if dates[e] != alternate[e]}
        assert changed == ({owner[begin], begin} if first else set())
        assert changed.isdisjoint(e for trip in pairs for e in trip)
        assert changed.isdisjoint(receipt[u, k] for u, k in receipt if u in (5, 27))
        for table in (dates, alternate):
            total = verify(data, table, start, copies)
            assert total == (635 if first else 633)
            test_dates(table, pairs, receipt, first)
        waits = [tab[end] - tab[begin] for tab in (dates, alternate)]
        outcomes.append(waits)
        print(f"{label} {len(base)} entries, {total} marks, {counts=} {waits=}")
    assert outcomes == [[29, 69], [53, 53]]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
