"""Use blank intake comparisons to date the three readers on all launches."""

from collections import Counter, defaultdict
from functools import cache
from itertools import groupby
from pathlib import Path
from runpy import run_path

LAB = Path(__file__).resolve().parents[3] / "independent_time"
BOOK = run_path(str(LAB / "read.py"))
Q = run_path(str(LAB / "pulse_rates.py"))
A, D = Q["ARRIVAL"], Q["DOOR"]
U, S = 65180, 65171


def diff(*parts):
    row = Counter()
    for sign, terms in parts:
        for k, v in terms.items():
            row[k] += sign * v
    return {k: v for k, v in row.items() if v}


def dates():
    raw = BOOK["load"]()
    _, readers, circuits, chart, _ = BOOK["LAB"]["layout"](202)
    sites = [u for u, *_ in readers]
    assert sites == [65266, U, 64128]

    def ledger(scan, key, cut):
        pages, _ = BOOK["validate_release"](
            chart, circuits, key, raw[f"202/{scan}"][key]
        )
        sent, received, n, _ = A["ledger"](chart, pages, set(chart), cut)
        return A["matched"](sent, received), n, pages

    # On the blank, equate signed path sums at a common intake. The
    # resulting constraints carry no identification of dates across runs.
    e, n, _ = ledger(0, "---", 80)
    labels, piv, adj = D["system"](e, n)
    assert Q["ordered"]((labels, piv, adj, []), {}) == []
    print(
        "Blank payments, unknowns, independent equations", len(e), len(labels), len(piv)
    )
    start = (sites[0], 1)
    t = {start: {}}
    queue = [start]
    for a in queue:
        for b, f, h, sign in adj[a]:
            if b not in t:
                t[b] = diff((1, t[a]), (sign, Counter([f, h])))
                queue.append(b)
    # Pick one reference intake per station. Take the first at each reader.
    ref = {}
    for (u, _), p in t.items():
        ref.setdefault(u, p)
    for u in sites:
        ref[u] = t[u, 1]
        assert sum(ref[u].values()) == 0
    gap = t[sites[0], 2]
    assert sum(gap.values()) == 4

    @cache
    def known(x, payers, y):
        terms = (("f", x, y), ("h", x, payers))
        if any(q not in labels for q in terms):
            return False
        # Reference intake offset minus its signed hop count times gap/2
        # defines a station correction. Each passage used must equal gap/2
        # after correction, for every solution of the calibration equations.
        cost = Counter(labels[q] for q in terms)
        row = diff((1, cost), (1, ref[x]), (-1, ref[y]))
        return not D["reduce"](diff((4, row), (-sum(row.values()), gap)), piv)

    routes = Counter()
    history = {}
    local = {}
    for scan in (0, 1):
        for key in raw[f"202/{scan}"]:
            e, n, pages = ledger(scan, key, 12)
            graph = defaultdict(list)
            witness = defaultdict(list)
            for (x, y, _), (i, j) in e.items():
                a, b = (x, i), (y, j)
                witness[a].append((b, 0, 1, 1))
                witness[b].append((a, 0, 1, -1))
                if known(x, n[a], y):
                    graph[a].append((b, 1))
                    graph[b].append((a, -1))
            # A common positive assignment exists even on unused links.
            assert Q["ordered"](({0: 0, 1: 1}, {}, witness, []), {}) == []
            dates = {start: 0}
            todo = [start]
            for a in todo:
                for b, sign in graph[a]:
                    if b not in dates:
                        todo.append(b)
                    assert dates.setdefault(b, dates[a] + sign) == dates[a] + sign
            for u in sites:
                assert [dates[u, i] for i in range(1, 13)] == list(range(0, 24, 2))
            # Test the two signed transfers at each intervening intake.
            # A fresh handling signature can have independently dated endpoints.
            edges = {(x, i, y, j) for (x, y, _), (i, j) in e.items()}
            for source, relay, reader in ((65178, 65183, 65180), (65158, 65153, 64128)):
                for k in range(1, 7):
                    i, j = 2 * k - 1, 2 * k
                    assert (dates[source, i], dates[relay, j], dates[reader, j]) == (
                        4 * k - 4,
                        4 * k - 3,
                        4 * k - 2,
                    )
                    first = (source, i, relay, j) in edges
                    second = (relay, j, reader, j) in edges
                    assert first == second
                    if k < 6:
                        assert dates[relay,j+1] == 4*k-1
                        assert ((reader,j,relay,j+1) in edges) == second
                    if first:
                        assert ((relay, j), 1) in graph[source, i]
                        via = ((reader, j), 1) in graph[relay, j]
                        routes["direct" if via else "endpoints"] += 1
                    else:
                        routes["absent"] += 1
            assert ((S, 2), 1) in graph[U, 1] and ((U, 2), 1) in graph[S, 2]
            assert dates[S, 2] == 1
            # S's book through its return issue to U, including payloads.
            assert pages[S][:6] == bytes((4, 5, 1, 2, 3, 0))
            history[scan, key] = pages[S][:6]
            # Compare complete issue and receipt prefixes, including marks,
            # through the three neighbouring replies at the quarter date.
            for u in (U, *chart[U][0]):
                cutoff = 1 if u == U else 2
                assert dates[u, cutoff] == cutoff - 1
                prefix = bytearray()
                intake = 0
                for incoming, group in groupby(pages[u], lambda op: op % 8 >= 3):
                    intake += incoming
                    if intake > cutoff:
                        break
                    prefix.extend(group)
                assert local.setdefault((u, key[1]), prefix) == prefix
    print("Two-transfer paths at the intervening marks", routes)
    assert routes == {"direct": 384, "endpoints": 384, "absent": 768}
    assert len(history) == 128 and len(set(history.values())) == 1
    print(len(history) * 36, "reader dates. S has one common first return prefix.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    dates()
