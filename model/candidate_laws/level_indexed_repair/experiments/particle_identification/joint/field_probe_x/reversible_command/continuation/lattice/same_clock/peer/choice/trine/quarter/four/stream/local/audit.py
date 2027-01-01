"""Check signed books and reconstruct the phase on causal prefixes of 0."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
H, N = P["H"], P["N"]


def network(row):
    ids = row["ids"]
    near, _ = P["chart"](row)
    order = [[ids.index(i) for i in seq if i >= 0] for seq in row["order"]]
    assert len(set(ids)) == len(ids) == 22
    for u, links in enumerate(near):
        assert sorted(order[u]) == sorted(v for v in links if v < 22)
        assert all(ids[u] % 2 != ids[v] % 2 for v in order[u])
    assert {(min(u, v), max(u, v)) for u, links in enumerate(order) for v in links} == {
        (v, i) for i, v in enumerate(P["PARENTS"], 1)
    }
    return near, order


def admissible(near):
    # No intervention can affect the first 640 inlets, whatever the hidden hands.
    limit = P["START"] + 127
    bounds = [3 * limit] * 21
    for _ in range(100):
        update = [
            (limit if u == 0 else 0)
            + sum((bounds[v] + 2) // 3 for v in near[u] if v < 21)
            for u in range(21)
        ]
        if update == bounds:
            break
        bounds = [min(a, b) for a, b in zip(bounds, update, strict=True)]
    assert max(bounds[u] for o in P["OFFERS"].values() for u in o) == 404 < P["TRIGGER"]


def ledger(row, hands, words, opening, grants, at, local=()):
    """Verify all issues, intakes, local funding cuts and clearing."""
    near, order = network(row)
    ids = row["ids"]
    surplus = [0] * 23
    for u, n in opening.items():
        surplus[u] += n
    credit = [0] * 22
    index = [0] * 22
    hand = list(hands)
    offered = {}
    lanes = [[i for i, u in enumerate(ids) if u % 2 == j] for j in (0, 1)]
    lane = 0
    plan = dict(local)
    while any(surplus[:-1]):
        incoming = {}
        for u in lanes[lane]:
            count = min(3, surplus[u])
            for _ in range(count):
                a = hand[u]
                assert words[u][index[u]] == a
                index[u] += 1
                hand[u] = (a + 1) % 3
                surplus[u] -= 1
                v = near[u][a]
                if v == 22:
                    surplus[22] += 1
                else:
                    incoming.setdefault(v, []).append(order[v].index(u))
        for v, slots in incoming.items():
            for slot in sorted(slots):
                assert words[v][index[v]] == 3 + slot
                index[v] += 1
            surplus[v] += len(slots)
            credit[v] += len(slots)
            if v in grants and str(ids[v]) not in offered and credit[v] >= P["TRIGGER"]:
                assert credit[v] - len(slots) < P["TRIGGER"]
                offered[str(ids[v])] = index[v]
                surplus[v] += grants[v]
        if index[0] in plan:
            assert lane == 0 and words[0][index[0] - 1] < 3
            surplus[0] += plan.pop(index[0])
        lane = 1 - lane
    assert not plan
    assert offered == at and len(offered) == len(grants)
    assert index == list(map(len, words)) and surplus[22] == sum(
        opening.values()
    ) + sum(grants.values()) + sum(dict(local).values())
    return tuple(hand), index[0] - credit[0]


def prices(row, book, offer):
    words = list(map(bytes.fromhex, book["words"]))
    hands, issued = ledger(
        row, row["first"], words, {21: P["DEPOSIT"]}, Counter(offer), book["at"]
    )
    result = []
    for job in P["JOBS"]:
        price, *records = book["jobs"][str(job)]
        assert len(records) == 2
        for units, raw in zip((price - 1, price), records, strict=True):
            _, n = ledger(row, hands, list(map(bytes.fromhex, raw)), {0: units}, {}, {})
            assert (n >= job) == (units == price)
        result.append(price)
    return issued, tuple(result)


def phases(row, book, offer):
    """Pull the signed prefix of each payer only as far as each matched issue."""
    near, order = network(row)
    words = list(map(bytes.fromhex, book["words"]))
    index = [0] * 21
    sent = [[0] * 21 for _ in index]
    balance = [0] * 21
    last = [None] * 21
    trigger = {row["ids"].index(int(u)): k for u, k in book["at"].items()}
    amounts = Counter(offer)
    charges = P["ID"]["charges"](near)

    def one(u):
        s = words[u][index[u]]
        index[u] += 1
        if index[u] == trigger.get(u, 0) + 1 and u in trigger:
            balance[u] += amounts[u]
        if s < 3:
            balance[u] -= 1
            assert balance[u] >= 0
            last[u] = s
            v = near[u][s]
            if v < 21:
                sent[u][v] += 1
            return False
        v = order[u][s - 3]
        if v < 21:
            while not sent[v][u]:
                one(v)
            sent[v][u] -= 1
        else:
            assert u == 0
        balance[u] += 1
        return v == 21

    def report(after):
        assert None not in last
        assert all(
            (index[u] > k) == after and index[u] != k for u, k in trigger.items()
        )
        doors = sum(charges[u][(a + 1) % 3] for u, a in enumerate(last))
        held = sum(h * c for h, c in zip(H, balance))
        pending = sum(n * H[v] for out in sent for v, n in enumerate(out))
        return (doors + held + pending) % N

    pairs = [[], []]
    for at in range(1, P["END"] + 1):
        while not one(0):
            pass
        for j in (0, 1):
            if 0 <= at - P["START"] - j * P["LAG"] < 128:
                pairs[j].append(report(bool(j)))
    return pairs
