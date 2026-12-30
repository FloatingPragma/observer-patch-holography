"""Find the first recorded credit reachable through each of two named listeners."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "causal.py"))
SITES = (16, 7, 12, 5)


def clock_transfer(preparation):
    parents, order, _ = C["graph"](preparation)
    book = preparation[1]
    credit_dates = {u: [] for u in SITES}
    for u in SITES:
        for i, op in enumerate(bytes.fromhex(book[str(u)]), 1):
            if op >= 3:
                credit_dates[u].append((u, i))

    # Latest credit at each named clock in the inclusive signed past of each event.
    receipts = {event: (j, n) for j, u in enumerate(SITES)
                for n, event in enumerate(credit_dates[u], 1)}
    past = {}
    for e in order:
        row = [0] * len(SITES)
        for p in parents[e]:
            row = list(map(max, row, past[p]))
        if e in receipts:
            j, n = receipts[e]
            row[j] = n
        past[e] = row

    def earliest(sender, n, receiver):
        if n is None:
            return None
        j = SITES.index(sender)
        return next((k for k, e in enumerate(credit_dates[receiver], 1)
                     if past[e][j] >= n), None)

    def via(n, middle):
        first = earliest(16, n, middle)
        return first, earliest(middle, first, 5)

    rows = [(n, via(n, 7), via(n, 12)) for n in range(1, len(credit_dates[16]) + 1)]
    # Independent reverse walks check the first reachable receipt and its predecessor.
    def verify_earliest(source, n, destination, k):
        start = credit_dates[source][n-1]
        for index, expected in ((k, True), (k-1, False)):
            if not index:
                continue
            todo, seen = [credit_dates[destination][index-1]], set()
            while todo:
                e = todo.pop()
                if e not in seen:
                    seen.add(e)
                    todo.extend(parents[e])
            assert (start in seen) == expected
    for n, through7, through12 in rows[:2]:
        for middle, (first, last) in ((7, through7), (12, through12)):
            verify_earliest(16, n, middle, first)
            verify_earliest(middle, first, 5, last)
    return rows


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for prep in C["W"]["preparations"]():
        q = prep[0][0]
        if q not in (95, 97, 98, 100):
            continue
        rows = clock_transfer(prep)
        assert rows[:2] == [(1, (2, 4), (4, 6)), (2, (4, 10), (5, 6))]
        counts = [0, 0, 0, 0]
        for _, (_, via7), (_, via12) in rows:
            if via7 is None or via12 is None:
                counts[3] += 1
            else:
                counts[1 + (via7 > via12) - (via7 < via12)] += 1
        expected = {95: [61, 0, 9, 3], 97: [63, 0, 12, 2],
                    98: [61, 3, 9, 4], 100: [70, 0, 9, 2]}
        assert counts == expected[q]
        print(q, rows[:2], "via 7 first / tie / via 12 first / unfinished", counts)


if __name__ == "__main__":
    main()
