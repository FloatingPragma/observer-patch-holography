"""Verify each paid boundary comparison, the harmonic consequence and its domain."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack

HERE = Path(__file__).resolve().parent
HIST = run_path(str(HERE.parent / "read.py"))


def read_arm(source, arm, rows, opening, sink, lit, vacant=False):
    stock = defaultdict(lambda: 1)
    stock[source] -= int(vacant)
    debit, credit, funds = Counter(), Counter(), Counter()
    received = []
    neighbours = [v for v in rows[source] if v in rows]
    assert set(map(int, arm["returns"])) == set(neighbours)
    assert all(w not in rows[v] for w in neighbours for v in neighbours)

    def price(u, offers):
        paid = []
        for t in offers:
            if t is None:
                assert stock[u] < 2
                funds[u, debit[u] + credit[u]] += 1
                stock[u] += 1
                continue
            owner, v, out, inc, d, c = t
            door = (opening.get(u, 0) + debit[u]) % 3
            assert (
                owner == u and out % 8 == door and rows[u][door] == v and stock[u] >= 2
            )
            debit[u] += 1
            assert d == debit[u]
            stock[u] -= 1
            if v == sink:
                assert inc is None and c is None
            else:
                credit[v] += 1
                assert c == credit[v] and inc >> 3 == out >> 3
                priority = sorted(j for j in rows[v] if j in rows)
                assert 3 <= inc % 8 < 3 + len(priority) and priority[inc % 8 - 3] == u
                stock[v] += 1
            paid.append(v)
        return offers.count(None), paid

    source_price, first = price(source, arm["turn"])
    assert first == (
        []
        if not lit
        else [rows[source][(opening.get(source, 0) + k) % 3] for k in range(3)]
    )
    assert source_price == (3 + int(vacant) if lit else 0)
    assert first.count(sink) == arm["turn_debits"]
    for v in neighbours:
        before = credit[v]
        assert before == int(lit)
        price_v, jobs = price(v, arm["returns"][str(v)])
        assert jobs[-1] == source and source not in jobs[:-1]
        received.append((v, price_v, jobs))
    assert sorted([[u, n, val] for (u, n), val in funds.items()]) == arm["funding"]
    assert (
        first.count(sink) + sum(jobs.count(sink) for _, _, jobs in received)
        == arm["total_debits"]
    )
    return source_price, received


def harmonic_consequence(sites, rows, exits, measured):
    # h-1 solves the homogeneous grounded Laplace problem exactly when the
    # measured outlet sum at each boundary agrees with its number of exits.
    assert all(measured.get(u, 0) == 3 - sum(v in rows for v in rows[u]) for u in sites)
    # A maximum or minimum can propagate along working doors to this boundary.
    # Compute that every worker has such a path.
    known = set(measured)
    queue = list(known)
    while queue:
        u = queue.pop()
        for v in rows[u]:
            if v in rows and v not in known:
                assert u in rows[v]
                known.add(v)
                queue.append(v)
    assert known == set(sites) and len(exits) == sum(measured.values())


def audit():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        data = json.load(f)
    sites, rows, exits = run_path(str(HERE.parents[5] / "outlet_fraction/read.py"))[
        "graph"
    ]()
    assert (data["level"], data["seed"]) == (202, 1480)
    sink = data["sink"]
    opening = {int(k): v for k, v in data["opening"].items()}
    assert set(opening) <= set(sites) and set(opening.values()) <= {1, 2}
    boundary = {u for u, k in exits}
    assert set(map(int, data["rows"])) == boundary
    measured = {}
    costs = Counter()
    total_funding = total_savings = 0
    for u in sorted(boundary):
        record = data["rows"][str(u)]
        _, dark = read_arm(u, record["dark"], rows, opening, sink, False)
        bill, illuminated = read_arm(u, record["lit"], rows, opening, sink, True)
        saving = 0
        for (v, old, previous), (w, new, current) in zip(
            dark, illuminated, strict=True
        ):
            assert v == w and previous == current and old - new == 1
            saving += old - new
            costs[old] += 1
        measured[u] = bill - saving
        assert measured[u] == record["lit"]["turn_debits"]
        total_funding += bill
        total_savings += saving
        if u in (228, 6259):
            extra, deposits = read_arm(
                u, record["vacant"], rows, opening, sink, True, True
            )
            assert extra == bill + 1 and deposits == illuminated
    assert len({v for u in boundary for v in rows[u] if v in rows}) == 400
    assert Counter(measured.values()) == {1: 222, 2: 104}
    assert (total_funding, total_savings, sum(measured.values())) == (978, 548, 430)
    assert costs == {1: 178, 2: 187, 3: 183}
    harmonic_consequence(sites, rows, exits, measured)
    # The two previously viable different-stock meters violate local deficits.
    missed = []
    for stocks, outlets in HIST["witnesses"](rows, exits):
        unresolved = {
            u for u in boundary if sum(outlets.get((u, k), 0) for k in range(3)) != 0
        }
        assert 6259 in unresolved
        missed.append(len(unresolved))
    # One positive witness to the opening left by these boundary sums alone.
    example = {(6259, 0): Fraction(1, 2), (6259, 2): Fraction(3, 2)}
    assert all(
        sum(example.get((u, k), 1) for owner, k in exits if owner == u) == d
        for u, d in measured.items()
    )
    # Earlier calibrated surveys have isolated a single debit on exactly one of these exits.
    with gzip.open(HERE.parents[1] / "books.json.gz", "rt") as f:
        earlier = json.load(f)
    assert earlier["sites"] == sites
    single = earlier["gates"]["253"]["panel"]["3046/0/1"]
    counts = dict(
        zip(sites, iter_unpack("<III", bytes.fromhex(single["paid"])), strict=True)
    )
    assert [(u, k, counts[u][k]) for u, k in exits if counts[u][k]] == [(6259, 0, 1)]
    print(
        f"326 measured boundary sums; {total_funding} grants less {total_savings} working discounts equals 430 debits."
    )
    print("Previous half and three-quarter inventories miss", missed, "per-payer sums.")
    return {
        "funding": total_funding,
        "working": total_savings,
        "outlets": sum(measured.values()),
        "sites": len(sites),
        "boundary": len(boundary),
        "prices": dict(costs),
        "missed": missed,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
