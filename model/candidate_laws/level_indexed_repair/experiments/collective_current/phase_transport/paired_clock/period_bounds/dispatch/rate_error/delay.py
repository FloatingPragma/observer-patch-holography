"""Quantify a delay that survives every choice of clock origins on four free runs."""
from collections import defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "extension.py"))
A, X, H = E["A"], E["X"], E["H"]
C, Q = (-4, -4), (-3, -3)
SECOND = "42c381af56605de1733923bfcb1b3bff7b7033a81f29e783bf00c9c34eb73916"
# Operation numbers of the incoming receipts, in path order.
RUNS = {
    19: ((15, 17, 19, 19), (200, 202, 202, 199)),
    25: ((11, 12, 13, 13), (194, 196, 197, 195)),
    22: ((3, 5, 7, 8), (207, 208, 208, 205)),
    28: ((5, 6, 7, 8), (207, 208, 209, 207)),
}


def panels():
    old = {tuple(key): panel for key, panel in A["read"](HERE / "later.json.gz", E["D"]["LATER"])}
    for name, digest in (("extension", E["DIGEST"]), ("second", SECOND)):
        for (mask, desc), trials in A["read"](HERE / (name + ".json.gz"), digest):
            assert not desc and trials[0] == trials[1]
            books, marks = A["R"]["decode"](trials[0])
            prior, seen = A["R"]["decode"](old.pop((mask, desc)))
            assert all(books[x][:len(w)] == w for x, w in prior.items())
            assert all(m[:len(w)] == w for m, w in zip(marks, seen, strict=True))
            ranks, sent = A["L"]["LEDGER"](books)
            A["C"]["reports"](books, sent, [(E["Y"], X, marks)])
            assert all(ranks[x, len(w)][0] >= 159 for x, w in books.items())
            yield mask, books, ranks, sent


def paths(mask, books, ranks, sent):
    outward, back = RUNS[mask]
    for sites, indices, steps in (((X, H, C, Q), outward, (3, 3, 3)),
                                  ((Q, C, H, X), back, (2, 2, 1))):
        for u, i, v, j, k in zip(sites[:-1], indices[:-1], sites[1:], indices[1:],
                                  steps, strict=True):
            assert books[u][i-1] >= 3 and sent[u, i+k] == (v, j)
            # The energy test needs distinct answers on each local span.
            assert len(set(books[u][i-1:i+k])) == k+1
            assert set(books[u][:150]) == set(range(6))
    x, a, c, q = outward
    r, b, e, y = back
    dx = ranks[X, y][0] - ranks[X, x][0]
    assert ranks[H, e][0] - ranks[H, a][0] == dx + 2
    assert ranks[Q, r][0] - ranks[Q, q][0] == dx
    # C pays Q between receiving Q's message and forwarding to H.
    early, late = (C, c+3), (C, b+1)
    u, i = sent[late]
    w = books[u]
    assert u == Q and w[i-2] < 3 <= w[i-1] and w[i] < 3
    assert ranks[u, i][0] == ranks[Q, r][0]+1
    return early, late


def feasible(books, ranks, sent, unit, flight, gap, radius, *, limits=None, exact=False,
             excursions=None, dates=None):
    """Construct dates, then verify every inequality directly with integers."""
    links = defaultdict(list)
    for x, w in books.items():
        for i, op in enumerate(w, 1):
            event = x, i
            if i > 1:
                links[x, i-1].append((event, gap))
            n = ranks[event][0]
            if op >= 3 and n <= 159:
                links[x].append((event, n*unit-radius))
                links[event].append((x, -n*unit-radius))
    for issue, receipt in sent.items():
        links[issue].append((receipt, flight))
        if exact:
            links[receipt].append((issue, -flight))
    for issue, bound in (limits or {}).items():
        links[sent[issue]].append((issue, -bound))
    for (u, v), weight in (excursions or {}).items():
        links[u].append((v, weight))
    z = defaultdict(int)
    queue = deque(links)
    pending = set(queue)
    counts = defaultdict(int)
    while queue:
        p = queue.popleft()
        pending.remove(p)
        counts[p] += 1
        assert counts[p] < 128, "Date construction did not converge"
        for q, increment in links[p]:
            if z[q] < z[p]+increment:
                z[q] = z[p]+increment
                if q not in pending:
                    queue.append(q)
                    pending.add(q)
    for x, w in books.items():
        for i, op in enumerate(w, 1):
            if i > 1:
                assert z[x, i] - z[x, i-1] >= gap
            n = ranks[x, i][0]
            if op >= 3 and n <= 159:
                assert abs(z[x, i] - z[x] - n*unit) <= radius
    durations = {s: z[t]-z[s] for s, t in sent.items()}
    assert min(durations.values()) >= flight
    assert not exact or set(durations.values()) == {flight}
    assert all(durations[s] <= t for s, t in (limits or {}).items())
    if dates is not None:
        assert not dates
        dates.update(z)
    return durations


def check():
    results = {}
    for mask, books, ranks, sent in panels():
        early, late = paths(mask, books, ranks, sent)
        for d, h in ((0, 2), (4, 2)):
            unit, radius = 2*d+5*h, (3*d+7*h)//2
            assert 4*radius == 2*unit+2*d+4*h == 6*d+14*h
            durations = feasible(books, ranks, sent, unit, d, h, radius,
                                 limits={late: d+2*h})
            assert durations[early] == d and durations[late] == d+2*h
        # Minimize the worst wait before any intake starts. Keep the
        # other receipts free, with only a lower bound on each delivery.
        heads = [u for u, (v, j) in sent.items() if j == 1 or books[v][j-2] < 3]
        assert len(heads) == (7721 if mask == 19 else 7722) and late in heads
        for gap, wait in ((9, 0), (11, 22)):
            assert wait == 77 + 11*gap + 4*11 - 4*55
            durations = feasible(books, ranks, sent, 77, 11, gap, 55,
                                 limits={u: 11+wait for u in heads})
            assert durations[early] == 11 and durations[late] == 11+wait
        # Same flight and tolerance as the reserved test, faster operations.
        feasible(books, ranks, sent, 14, 2, 1, 10, exact=True)
        results[mask] = len(sent), (late[1], sent[late][1])
    assert set(results) == set(RUNS)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
