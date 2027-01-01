"""Predict a change inside an unobserved path from A and Y, then open the books."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "read.py"))
TERMINALS = (3, 7)


def inverse(g):
    (a, b), (c, d) = g
    det = a * d - b * c
    assert b == c and det > 0
    return ((d / det, -b / det), (-c / det, a / det))


def predict(g, dose):
    """Only two buyers' two terminal readings and the planned purchase enter."""
    k = inverse(g)
    D = -1 / k[0][1]
    # D=1 for adjacency. Two or more hidden relays would give D>21/4.
    assert F(5, 2) < D <= 3 and 3 - D == F(3, 7)
    change = 1 / D - F(1, 3)
    new = inverse([[v + change for v in row] for row in k])
    assert all(new[i][j] < g[i][j] for i, j in product(range(2), repeat=2))
    forecasts = []
    for j in range(2):
        a, y = (row[j] * dose for row in new)
        forecasts.append((a, y, (a + y) / 3))
    return forecasts


def forecast(row, dose):
    sites = row["sites"]
    prior = max(
        int(key.split("-")[1])
        for key in row["purchases"]
        if int(key.split("-")[0]) in TERMINALS
    )
    columns = []
    for u in TERMINALS:
        words = row["purchases"][f"{u}-{prior}"]
        column = []
        for v in TERMINALS:
            w = bytes.fromhex(words[sites.index(v)])
            assert w.count(0) == w.count(1) == w.count(2)
            column.append(F(w.count(0), prior))
        columns.append(column)
    return predict(columns, dose)


def reveal_old(old, prior):
    # Directly check the inferred 3/7 side return on the original relay's book.
    i = old["sites"].index(0)
    outgoing = old["doors"][i].index(5)
    incoming = 3 + old["incoming"][i].index(5)
    for buyer in TERMINALS:
        word = bytes.fromhex(old["purchases"][f"{buyer}-{prior}"][i])
        assert word.count(outgoing) > 0
        assert 7 * word.count(incoming) == 3 * word.count(outgoing)


def chart(old, row):
    """Check that only the registered branch has been removed."""
    sites = row["sites"]
    assert sites == [i for i in old["sites"] if i not in (5, 12, 14)]
    for field in ("first", "stock"):
        assert row[field] == [old[field][old["sites"].index(i)] for i in sites]
    assert row["priority"] == old["priority"]
    sink = row["sink"]
    assert sink not in sites
    doors = []
    slots = []
    for u in sites:
        i = old["sites"].index(u)
        ds = [v if v in sites else sink for v in old["doors"][i]]
        incoming = [v for v in old["incoming"][i] if v in sites]
        assert ds == row["doors"][len(doors)]
        assert incoming + [-1] * (3 - len(incoming)) == row["incoming"][len(slots)]
        doors.append([(sites + [sink]).index(v) for v in ds])
        slots.append({sites.index(v): 3 + k for k, v in enumerate(incoming)})
    return doors, slots


def echoes(sites, words, graph, payer, priority):
    """Match payments by directed ordinal and date only on P's payer receipts."""
    d, slots = graph
    p = sites.index(8)
    pilot = slots[p][sites.index(payer)]
    paid = E["match"](words, *graph)
    w = words[p]
    runs, dates, ends = E["clock"](w, pilot)
    count = Counter()
    paths = {(3,): 1, (3, 0, 3): 2, (3, 0, 7, 0, 3): 3}
    for launch, v in enumerate(w):
        if v >= 3 or d[p][v] != sites.index(3):
            continue
        pay = (p, launch)
        path = []
        while pay in paid:
            i, k = paid[pay]
            if i == p:
                break
            t = words[i]
            if (
                (k and t[k - 1] >= 3)
                or k + 1 >= len(t)
                or t[k + 1] >= 3
                or (k + 2 < len(t) and t[k + 2] < 3)
            ):
                count["mixed"] += 1
                break
            path.append(sites[i])
            pay = i, k + 1
        else:
            count["exit"] += 1
            continue
        if i != p:
            continue
        first, last = dates[launch], dates[k]
        if first < 0 or any(n != 1 for n in runs[first : last + 1]):
            count["unmarked"] += 1
            continue
        lag = w[launch + 1 : ends[last] + 1].count(pilot)
        key = paths.get(tuple(path), "other")
        if key != "other":
            assert lag == key
        count[key] += 1
        assert w[launch + 1 : k + 1].count(pilot) == lag - int(not priority)
    assert count.total() == w.count(d[p].index(sites.index(3)))
    return count


def observe(old, row, expected, payer, priority, dose):
    sites = row["sites"]
    graph = chart(old, row)
    stock = [300 * int(v == payer) for v in sites]
    assert row["stock"] == [a + 1 for a in stock]
    words = list(map(bytes.fromhex, row["words"]))
    settle = E["R"]["settle"]
    hands, lane, *_ = settle(row, graph, stock, row["first"], 0, words, 1)
    timed = echoes(sites, words, graph, payer, priority)
    assert all(w for w in words)
    assert len(row["purchases"]) == 4
    for buyer, readings in zip(TERMINALS, expected, strict=True):
        for amount in (dose, dose - 1):
            raw = list(map(bytes.fromhex, row["purchases"][f"{buyer}-{amount}"]))
            budget = [amount * int(v == buyer) for v in sites]
            final = settle(row, graph, budget, hands, lane, raw, 1)[0]
            assert (final == hands) == (amount == dose)
            if amount == dose:
                assert all(w.count(0) == w.count(1) == w.count(2) for w in raw)
                assert (
                    tuple(raw[sites.index(v)].count(0) for v in (3, 7, 0)) == readings
                )
            else:
                # A single door at the buyer gives the same count even one unit short.
                w = raw[sites.index(buyer)]
                assert (
                    w.count(0) == readings[TERMINALS.index(buyer)]
                    and w.count(1) == w.count(0) - 1
                )
    return timed


def check():
    archive = json.loads(
        decompress((HERE.parent / "branch" / "books.json.gz").read_bytes())
    )
    prepared = []
    for old, (payer, priority, leaf) in zip(
        archive[:8], product((19, 21), (False, True), (False, True)), strict=True
    ):
        assert (
            old["sites"][13] == payer
            and old["priority"] == priority
            and old["stock"][13] == 301
        )
        assert (35 in old["sites"]) == leaf
        dose = 37149 if leaf else 7343
        expected = forecast(old, dose)
        prepared.append((old, expected, payer, priority, dose))
    new = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    for row, (old, expected, payer, priority, dose) in zip(new, prepared, strict=True):
        timed = observe(old, row, expected, payer, priority, dose)
        reveal_old(old, 5894 if dose == 7343 else 29778)
        assert timed == {1: 11, 2: 3, 3: 2, "exit": 27}
    print("48 turn counts, 16 failed short restorations, 128 timed returns")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
