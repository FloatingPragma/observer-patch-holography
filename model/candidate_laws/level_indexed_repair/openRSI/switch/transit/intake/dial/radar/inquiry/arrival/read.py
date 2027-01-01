"""Recover the first relay reports from three pairs of original signed records."""

from bisect import bisect_left
from collections import Counter
from pathlib import Path
from runpy import run_path
from gzip import decompress
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "relay.py"))
D = R["D"]
ids = R["ids"]
SHA = "ba5d5c395ae34ff04908e1b63ce52464ff2055d45a04738cf78ff42b5841bfc4"


def load():
    raw = decompress((HERE / "pairs.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def replay(paid):
    # Each entry contains the newest eight credits known on that receipt.
    known = [[(0,) * len(ids)] for _ in ids]
    pending = []
    for u, row in enumerate(paid):
        for r, v, i in row:
            pending.append(
                (u, v, bisect_left(paid[v], (i,)), bisect_left(row, (r,)) + 1)
            )
    while pending:
        later = []
        for u, v, k, j in pending:
            if len(known[u]) < j or len(known[v]) <= k:
                later.append((u, v, k, j))
                continue
            a, b = known[u][-1], known[v][k]
            assert b[u] < j == len(known[u])
            known[u].append(
                tuple(j if h == u else max(a[h], b[h]) for h in range(len(ids)))
            )
        assert len(later) < len(pending)
        pending = later
    return known


def bearing(paid, known, marks, readers, near, far):
    # Use three registered copies. Check both directions of every mark.
    sources = dict(zip(readers, marks, strict=True))
    for u, (view, reverse) in sources.items():
        assert view == [x[far] for x in known[u][1:]]
        assert reverse == [x[u] for x in known[far][1:]]
    coverage = [0]
    for _, u, i in paid[near]:
        count = bisect_left(paid[u], (i,))
        value = sources[u][0][count - 1] if count else 0
        coverage.append(max(coverage[-1], value))
    assert coverage == [x[far] for x in known[near]]
    return coverage


def leg(paid, turns, u, k, v, j, limit, route):
    # Backtrack every path from the last admission to the first report.
    assert D["options"](paid, u, k, v, j) == tuple(range(1, limit + 1))
    base = bisect_left(turns[u], paid[u][k - 1][0])
    launch = turns[u][base + limit - 1]
    chains = R["paths"](paid, u, launch, v, paid[v][j - 1][0])
    assert [tuple(at for at, _, _, _ in p) + (v,) for p in chains] == [route]
    return chains[0]


def rates(paid, turns):
    # For either assignment of home and far, H1 precedes F_(1+a)
    # and F150 precedes H_(150+b). Eliminate any relative offset.
    for u, v in ((0, 7), (7, 0)):
        a = bisect_left(turns[v], R["first"](paid, u, turns[u][0])[v])
        b = bisect_left(turns[u], R["first"](paid, v, turns[v][149])[u]) - 149
        assert 0 < a < 149 and 0 < b <= 10
        assert 10 * (149 + b) <= 11 * (149 - a)


def duration(chain, dates):
    flight = service = 0
    for k, (u, i, v, r) in enumerate(chain):
        flight += dates[v][r] - dates[u][i]
        if k:
            service += dates[u][i] - dates[u][chain[k - 1][3]]
    return flight, service


def prices():
    raw = decompress((HERE / "work.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "45155e8b634e789e55d92f18fd20a5b6a42e9432e87be1a7e297b1580b2ec847"
    )
    costs = {}
    for pr, pair, h, first, source, orders in json.loads(raw):
        key = (pr, tuple(pair), tuple(h), first, source)
        assert key not in costs
        # Read occupation from the price of the FIRST requested job.
        single = orders[0][0][0] - 1
        assert single in (0, 1) and pair[single] == source
        for (fees, pages), (u, v) in zip(orders, (pair, pair[::-1]), strict=True):
            assert sum(fees) == 6
            assert fees == ([1] * 6 if u == source else [2, 1, 1, 0, 1, 1])
            ledgers = [[] for _ in ids]
            for payer in (u, v):
                i = ids.index(payer)
                for n in range(3):
                    door = (h[i] + n) % 3
                    ledgers[i].append(door)
                    neighbour = D["P"]["NEAR"][i][door]
                    if neighbour != 42:
                        slot = D["P"]["slots"](pr)[neighbour].index(payer)
                        ledgers[ids.index(neighbour)].append(3 + slot)
            assert pages == {
                str(u): bytes(w).hex() for u, w in zip(ids, ledgers, strict=True) if w
            }
        costs[key] = single
    assert len(costs) == 40
    return costs


def read(row, single):
    pr, pair, hand, first, m, source, slot, words, marks = row
    assert pair in ([21, 38], [10, 3])
    home, near, relay, far = (0, 1, 4, 7) if pair[0] == 21 else (7, 4, 1, 0)
    alt = 6 if not home else 3
    assert pair[single] == source
    books = tuple(map(bytes.fromhex, words))
    paid = D["routes"](pr, books)
    turns = [[i for i, op in enumerate(b) if op == 2] for b in books]
    for u in (home, far):
        assert len(turns[u]) == 160
        assert [x for x in books[u] if x < 3] == (
            [0, 1, 2] if u == 0 else [1, 2, 0]
        ) * 160
        assert all((r - i) % 3 == 0 for i, (r, _, _) in enumerate(paid[u]))
    if m:
        assert sum(v == far and r < slot for r, v, _ in paid[relay]) == m
        assert books[relay][slot - 1] >= 3 > books[relay][slot]
    else:
        assert slot is None
    known = replay(paid)
    if m:
        at = bisect_left(paid[relay], (slot,))
        assert known[relay][at][home] >= 4

    readers = (home, ids.index(pair[0]), alt)
    view = bearing(paid, known, marks, readers, near, far)
    incoming, outgoing = marks[0]
    k = 53 - incoming[2]
    assert k in (52, 53)
    j = bisect_left(outgoing, k) + 1
    n = bisect_left(incoming, j) + 1
    i = bisect_left(view, j)
    door = paid[near][i - 1][1]

    def turn(u, h):
        return bisect_left(turns[u], paid[u][h - 1][0])

    gap = turn(home, n) - turn(home, k)
    assert 105 <= turn(home, k) <= 107
    assert (n - k, gap, door) == (
        (3 + single, 6 + 2 * single, readers[1 + single]) if m else (5, 10, readers[1])
    )
    assert (turn(home, n) - turn(home, n - 1)) == 2
    assert incoming[n - 1] == view[i] == j + (single if m else 1)
    count = sum(len(x) for pairmarks in marks for x in pairmarks)
    proposal = []
    if m:
        assert j == 53 + incoming[3] and outgoing[j - 1] == k
        assert turn(far, j) - turn(home, k) in (3, 4)
        rates(paid, turns)
        source_arm = (0, 1, 2, 3, 4, 7) if not home else (7, 4, 5, 6, 1, 0)
        other_arm = (0, 1, 6, 5, 4, 7) if not home else (7, 4, 3, 2, 1, 0)
        out = leg(paid, turns, home, k, far, j, 2, other_arm)
        back = leg(
            paid,
            turns,
            far,
            j,
            home,
            n,
            1 + single,
            (other_arm if single else source_arm)[::-1],
        )
        for delay in (100, 200):
            dates = R["witness"](
                books, paid, delay, 1, lead=2500 - 3000 * (first == 19)
            )
            fo, so = duration(out, dates)
            fb, sb = duration(back, dates)
            assert fo == fb == 5 * delay
            proposal.append(so + sb)
    signed = (
        (books[home], books[far])
        if m
        else (
            tuple(b for u, b in zip(ids, books, strict=True) if u not in pair),
            marks[0],
        )
    )
    return (k, j, turn(home, k), turn(far, j)), signed, proposal, count


def check():
    costs = prices()
    trials = Counter()
    comparisons = {}
    total = 0
    for row in load():
        pr, pair, hand, first, m, source, *_ = row
        key = (pr, tuple(pair), tuple(hand), first, m)
        ss = comparisons.setdefault(key, {})
        assert source not in ss
        info, signed, proposal, count = read(
            row, costs[pr, tuple(pair), tuple(hand), first, source]
        )
        ss[source] = info, signed, proposal
        trials[m] += 1
        total += count
    for (pr, pair, hand, first, m), ss in comparisons.items():
        a, b = map(ss.get, pair)
        assert a[:2] == b[:2]
        if m:
            # Equal flight cost. The measured books require longer service
            # on the second purchase in both example conversions.
            assert all(55 * (y - x) > 3000 * 4 for x, y in zip(a[2], b[2], strict=True))
    assert trials == {key: 40 for key in (0, 66, 80, 81, 82, 83)}
    assert total == 132968 and len(comparisons) == 120
    print("Paired echoes", trials, "registered marks", total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
