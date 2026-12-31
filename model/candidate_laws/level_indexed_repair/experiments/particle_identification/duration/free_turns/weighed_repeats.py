"""Independently price the repeated intakes on the B clock, one fork per site."""

from collections import Counter
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "weighed_time.py"))
A, R, N, K = (W[k] for k in ("A", "R", "N", "K"))


def remembered(chart, books, panel):
    """Mark the ordinal of a single receipt after the very same single intake."""
    repeated = set()
    for k, tape in books.items():
        u = int(k)
        inc = chart[u][1]
        heard = Counter()
        previous = ()
        for credit, group in groupby(bytes.fromhex(tape), lambda i: i >= 3):
            if credit:
                current = tuple(inc[i-3] for i in group)
                heard.update(current)
                if len(current) == 1 and previous == current:
                    p, = current
                    repeated.add((p, u, heard[p]))
                previous = current
    for a, b, key, payers in panel:
        yield a, b, key + (1,) if a in repeated else key, payers


def extra(chart, books, p, u, v):
    """Check all three branches from one incoming payment to a shared exit."""
    doors = chart[p][0]
    homes = set(doors) | {y for x in doors for y in chart[x][0]}
    assert len(homes) == 10 and -1 not in homes
    # The ten occupied registers can start forwarding on their first intake.
    panel = list(A["passages"](chart, books, homes, launch=True))
    W["witness"](chart, books, panel)
    marked = list(remembered(chart, books, panel))
    start = (u, p, 1)
    target = (p, u, (p,), v, 1, 0, 1)
    assert A["C"]["entries"](chart, books, p)[:4] == [-u] + chart[p][1]
    ends = set()
    for x in doors:
        out = chart[x][0]
        i = out.index(p)
        y, z = out[(i+1) % 3], out[(i+2) % 3]
        end, terms = A["trace"](marked, start, [p, x, y, x, z, x, p, u])
        assert sum(terms.values()) == 7
        assert terms.get(target, 0) == int(x == u)
        assert [k for k in terms if len(k) == 7] == ([target] if x == u else [])
        ends.add(end)
    assert ends == {(p, u, 3)}
    return marked


def longer_memory(chart, books, fourth=False):
    """Report a matching issue after three or four specified single intakes."""
    u = 32674323
    out, inc = chart[u]
    test = [(32674332,), (32674326,), (32674332,)]
    if fourth:
        test.append((33360908,))
    history = []
    for credit, group in groupby(bytes.fromhex(books.get(str(u), "")), lambda i: i >= 3):
        ops = list(group)
        if credit:
            history.append(tuple(inc[i-3] for i in ops))
        elif history[-len(test):] == test:
            if len(ops) == 1 and out[ops[0]] == (32674332 if fourth else 33360908):
                yield len(history)


def extended(chart, pulses, targets):
    data = R["load"]("weighed_repeats.json.gz",
                     "18a389d8826d1e2801c0b02f25c753e8cb5525079017aec1628907fbb09e15f3")
    for k, pair in data["chart"].items():
        assert chart.setdefault(int(k), pair) == pair
    for book in [*pulses.values(), *data["pulses"].values()]:
        assert not list(longer_memory(chart, book))
        assert not list(longer_memory(chart, book, fourth=True))
    boundary = R["load"]("weighed_network.json.gz",
                         "71df163ca8e17ed84244000d9ae17abe1171c9ae8af8b3e62a0bedcf44b0cecc")
    for k, pair in boundary["chart"].items():
        assert chart.setdefault(int(k), pair) == pair
    for name, book in boundary["pulses"].items():
        assert list(longer_memory(chart, book)) == ([35] if name == "217" else [])
        assert not list(longer_memory(chart, book, fourth=True))
    assert len(targets) == 32
    assert set(data["pulses"]) == {str(u) for _, u, _ in targets}
    purchases = []
    for seed in range(194, 212):
        books = pulses[str(seed)]
        panel = A["passages"](chart, books, set(chart))
        purchases.append(list(remembered(chart, books, panel)))
    unit, _ = W["standards"](chart, pulses["194"], purchases[0])
    extra_panels = [extra(chart, data["pulses"][str(u)], p, u, v) for p, u, v in targets]
    assert sum(map(len, extra_panels)) == 1218
    cal = A["Calibration"](*purchases, *extra_panels, select=W["thin"])
    for p, u, v in targets:
        key = (p, u, (p,), v, 1, 0)
        assert cal.implies({key: 1, key+(1,): -1})
    return cal, unit


def main():
    data = W["archive"]()
    chart = {int(u): pair for u, pair in data["chart"].items()}
    targets = list(W["targets"]())
    cal, unit = extended(chart, data["pulses"], targets)
    books = W["flight_books"]()
    panel = A["passages"](chart, books, set(chart), launch=True)
    marked = list(remembered(chart, books, panel))
    path = R["follow"](chart, books, N)
    marks = [i for i, edge in enumerate(pairwise(path), 1) if edge == (K, N)]
    assert list(longer_memory(chart, books)) == [3]
    assert list(longer_memory(chart, books, fourth=True)) == [4]
    assert [i for i in range(1, marks[3]) if path[i] == 32674323] == [20, 52, 58, 60]
    assert marks[2] < 58 < 60 < marks[3]
    visits = Counter()
    for n, (i, j), duration in zip(range(1, 9), pairwise(marks), W["PERIODS"], strict=True):
        end, terms = A["trace"](marked, (K, N, n), path[i:j+1])
        assert end == (K, N, n+1)
        visits.update({(k[0], k[1], k[3]): count for k, count in terms.items() if len(k) == 7})
        assert cal.implies(A["add"](terms, unit, -duration))
    assert visits == Counter(targets)
    print("All eight spans hold with 32 separately tested repeat delays.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
