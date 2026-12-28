"""Predict the fresh assay from earlier measured doors and the ordinary local service."""

from collections import Counter, defaultdict


def initial_hands(reference):
    # A first issue of any complete exposure identifies this hand at opening.
    # A never-issued hand in this fixture starts at the ordinary zero setting.
    hands = {}
    for case in reference["shots"]["0/0"].values():
        first = {}
        for stage in (*case["stages"], case["task"], case["probe"]):
            for label, raw in stage["books"].items():
                site = int(label)
                if site not in first:
                    k = next((k for k in bytes.fromhex(raw) if k < 3), None)
                    if k is not None:
                        first[site] = k
        for site, k in first.items():
            assert hands.setdefault(site, k) == k
    return hands


def forecast(reference, pair, hands, reverse=False):
    """The pre-survey archive supplies the roster. Unknown fringe sites may only absorb."""
    roster = reference["rosters"][int(reverse)]
    stock = Counter(reference["parked"])
    hand = hands.copy()
    lane = 0
    for grants in (pair, (32670746, 32670739), reference["sites"]):
        stock.update(grants)
        books = defaultdict(bytearray)
        quiet = 0
        while quiet < 2:
            incoming = defaultdict(list)
            paid = 0
            for u in list(stock):
                if u % 2 != lane or stock[u] < 2:
                    continue
                doors = roster[str(u)][0]
                for _ in range(min(3, stock[u] - 1)):
                    k = hand.get(u, 0)
                    v = doors[k]
                    books[u].append(k)
                    hand[u] = (k + 1) % 3
                    stock[u] -= 1
                    paid += 1
                    if v // 2 % 257 != 139:
                        incoming[v].append(u)
            for v, payers in incoming.items():
                stock[v] += len(payers)
                if str(v) in roster:
                    rank = roster[str(v)][1].index
                    books[v].extend(3 + k for k in sorted(map(rank, payers)))
                else:
                    # The only new endpoints are unoccupied one-credit fringe sites.
                    assert stock[v] == 1
            lane = 1 - lane
            quiet = 0 if paid else quiet + 1
    return books
