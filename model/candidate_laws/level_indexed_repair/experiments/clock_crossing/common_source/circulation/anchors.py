"""Calibrating from earlier exchanges and an escape at arbitrarily small error."""

from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path


RELAY = run_path(str(Path(__file__).with_name("relay.py")))
REPORT = RELAY["R"]
V, F = REPORT["V"], REPORT["F"]
PATHS = ((17, 18, 11, 14, 29, 30), (26, 25, 8, 5, 16, 19), (4, 9, 6, 3, 12, 15, 10))


def alternating(books, u, v):
    """Three matched tickets, ordered at both ends, with alternating payers."""
    peer = {ticket: k for k, (ticket, _) in enumerate(books[v])}
    rows = [(i, peer[t], side) for i, (t, side) in enumerate(books[u]) if v in t[:2]]
    for a, b, c in combinations(rows, 3):
        if a[1] < b[1] < c[1] and a[2] == c[2] != b[2]:
            return a, b, c
    raise ValueError("No ordered alternating triple")


def anchors(data, opening):
    books = F["payments"](data, opening)
    vertices = [u for path in PATHS for u in path]
    assert len(set(vertices)) == len(vertices) and not set(vertices) & F["DONORS"]
    assert {path[0] for path in PATHS} == F["FIRST"]
    assert {path[-1] for path in PATHS} == F["SECOND"]
    return {(u, v): alternating(books, u, v) for path in PATHS for u, v in pairwise(path)}


def lags(data, words, dates):
    """No clock is supplied by the ticket numbers. Check a proposed dating."""
    sent, received = {}, {}
    for events, times in zip(F["payments"](data, words), dates, strict=True):
        assert all(t < r for t, r in pairwise(times))
        for (ticket, side), time in zip(events, times, strict=True):
            if ticket[1] != data["sink"]:
                (sent, received)[side][ticket] = time
    assert sent.keys() == received.keys()
    result = {e: received[e]-t for e, t in sent.items()}
    assert min(result.values()) > 0
    return result


def compare(data, opening, samples, factor):
    """factor=None tests exact opening lags. K>16 tests the near match."""
    flights = RELAY["paths"](data, opening)
    tables, _ = RELAY["dates"](data, samples, flights, True, door=True, second=True)
    # One common opening with unit lags. Treat even donors as equal here.
    dag, books = F["union_order"](data, [opening, opening], set())
    ranks = F["levels"](dag)
    end = max(ranks.values())+1
    prefix = [[2*(ranks[e]-end)+side for e, side in row] for row in books[0]]
    F["audit"](data, opening, prefix)
    if factor is not None and factor <= 16:
        raise ValueError("Use a factor above 16")
    both, delays = [], []
    for k, case in enumerate(tables):
        dates = []
        for u, (prior, row) in enumerate(zip(prefix, case, strict=True)):
            if factor is None:
                dates.append(prior+row)
                continue
            shift = 16*k*int(u in F["FIRST"])
            dates.append([factor*t+shift for t in prior] +
                         [t+(factor-1)*max(0, t-24)+(shift if j >= 2 else 0)
                          for j, t in enumerate(row)])
        words = [a+b for a, b in zip(opening, samples[k], strict=True)]
        # Even the controller's hidden order of clearances is respected.
        trial = data["trials"][7*k]
        start = list(map(len, opening))
        prior_end = max(row[j-1] for row, j in zip(dates, start, strict=True))
        for stop in trial["cuts"][:3]:
            interval = [t for row, a, b in zip(dates, start, stop, strict=True) for t in row[a:b]]
            assert min(interval) > prior_end
            prior_end = max(interval)
            start = stop
        delays.append(lags(data, words, dates))
        both.append(dates)
    a, b = delays
    assert a.keys() == b.keys()
    varied = set()
    for u in range(len(opening)):
        if u in F["DONORS"]:
            continue
        if factor is None:
            if both[0][u] != both[1][u]:
                varied.add(u)
        else:
            assert {y-x for x, y in zip(both[0][u], both[1][u], strict=True)} == {
                16*int(u in F["FIRST"])}
    for path in PATHS:
        u, v = path[0], path[-1]
        assert [d[u][len(opening[u])] < d[v][len(opening[v])] for d in both] == [True, False]
    if factor is None:
        assert varied == F["FIRST"] and set(a.values()) == set(b.values()) == {1}
    else:
        changes = {(a[e], b[e]) for e in a if a[e] != b[e]}
        assert changes == {(factor, factor+16), (factor, factor-16)}


def check():
    for data in V["load"]():
        opening, samples = REPORT["train"](data)
        assert len(anchors(data, opening)) == 16
        for factor in (None, 17, 10**9):
            compare(data, opening, samples, factor)
    print("Both priorities. Three disjoint paths. 48 earlier exchanges per opening.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
