"""Absolute names, grants and independent replay of the signed books."""

from collections import Counter
from itertools import combinations_with_replacement, groupby

IDS = (19, 8, 21, 38, 23, 10, 3, 40)
FIRST = (0, 1, 0, 2, 1, 1, 0, 1)
NEAR = (
    (42, 42, 8),
    (19, 21, 3),
    (42, 38, 8),
    (23, 21, 42),
    (40, 10, 38),
    (23, 42, 3),
    (8, 10, 42),
    (42, 42, 23),
)
PEERS = ((8,), (3, 19, 21), (8, 38), (21, 23), (10, 38, 40), (3, 23), (8, 10), (23,))
COMMANDS = ((21, 10), (38, 3), (8, 23))
BUDGET = 1500
SPAN = 64
TURNS = 7 * SPAN


def plans():
    for n in (4, 6):
        yield from combinations_with_replacement(IDS[1:7], n)


def slots(pr):
    return {u: (v[::-1] if pr else v) for u, v in zip(IDS, PEERS, strict=True)}


def thresholds(pair):
    ask = {u: [] for u in IDS}
    for u in pair:
        ask[u] = [(SPAN if u in (8, 23) else 48) * j for j in range(1, 5)]
    ask[8].append(5 * SPAN)
    ask[23].append(6 * SPAN)
    return ask


def costs(pair):
    c = Counter(pair * 4)
    c.update([8, 23])
    return dict(c)


def triggers(books, pr, pair):
    # Audit each grant position from the local book alone.
    result = []
    for u, ask in thresholds(pair).items():
        if not ask:
            continue
        sponsor = {8: 19, 23: 40}.get(u)
        slot = 3 + slots(pr)[u].index(sponsor) if sponsor else None
        index = tally = 0
        for inc, values in groupby(books[IDS.index(u)], lambda x: x >= 3):
            values = tuple(values)
            index += len(values)
            if inc:
                tally += values.count(slot) if sponsor else len(values)
                if ask and tally >= ask[0]:
                    result.append([u, index])
                    ask.pop(0)
        assert not ask
    return sorted(result)


def simulate(plan, pair, pr, first=FIRST):
    hands = dict(zip(IDS, first, strict=True))
    doors = dict(zip(IDS, NEAR, strict=True))
    due = thresholds(pair)
    tally = dict.fromkeys(IDS, 0)
    grants = []
    stock = dict.fromkeys(IDS, 0)
    stock[19] = stock[40] = BUDGET
    for u in plan:
        stock[u] += 1
    log = {u: bytearray() for u in IDS}
    lanes = [[u for u in IDS if u % 2 == p] for p in (0, 1)]
    codes = {(v, u): 3 + j for v, x in slots(pr).items() for j, u in enumerate(x)}
    for half in range(2 * TURNS):
        inbox = {}
        for u in lanes[half % 2]:
            work = min(3, stock[u])
            stock[u] -= work
            for _ in range(work):
                j = hands[u]
                v = doors[u][j]
                hands[u] = (j + 1) % 3
                log[u].append(j)
                if v != 42:
                    inbox.setdefault(v, []).append(codes[v, u])
                    tally[v] += int((v != 8 or u == 19) and (v != 23 or u == 40))
        paid = []
        for v, lst in inbox.items():
            log[v].extend(sorted(lst))
            stock[v] += len(lst)
            if due[v] and tally[v] >= due[v][0]:
                due[v].pop(0)
                stock[v] += 1
                paid.append(v)
        if paid:
            grants.append((half + 1, sorted(paid)))
    assert not any(due.values())
    return tuple(bytes(log[u]) for u in IDS), grants
