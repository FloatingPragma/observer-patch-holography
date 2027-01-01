"""From 18's records to successive A replies on P's payer clock."""

from functools import lru_cache

# Positions in the fixed core. OUT is a collector, or the door under test at B.
A, B, P, S, OUT = 1, 8, 12, 13, 14
HORIZON = 1000


def fixed(plain):
    ids = plain["sites"]
    assert len(ids) == OUT
    doors = tuple(
        tuple((ids + [plain["sink"]]).index(u) for u in d) for d in plain["doors"]
    )
    lanes = tuple(
        tuple(i for i, v in enumerate(ids) if v % 2 == side and i != S)
        for side in (1, 0)
    )
    return doors, lanes, tuple(plain["first"])


def settled(core, issued):
    """Cut at B. Insert its measured outbound counts into the remaining graph."""
    doors, _, first = core
    hands = list(first)
    stock = [0] * OUT
    stock[S] = 300

    def pay(i):
        v = doors[i][hands[i]]
        hands[i] = (hands[i] + 1) % 3
        if v not in (OUT, B):
            stock[v] += 1

    for _ in range(issued):
        pay(B)
    while any(stock):
        i = next(k for k, n in enumerate(stock) if n)
        stock[i] -= 1
        pay(i)
    return tuple(hands)


def local(early, grants):
    """The issue count and the bits of the tested door, without partner names."""
    replies = []
    for w in grants:
        assert len(w) % 2 == 1 and all((v < 3) == (j % 2 == 0) for j, v in enumerate(w))
        replies.extend(int(j + 1 < len(w)) for j, v in enumerate(w) if v == 1)
    return sum(v < 3 for v in early), tuple(replies)


def stream(core, ready, bits, first_lag, shorten):
    doors, lanes, _ = core
    hands = list(ready)
    due = 0
    stock = [0] * OUT
    previous = None
    sent = []
    received = []
    for mark in range(1, HORIZON + 1):
        # A mark closes on P when S pays. S is funded for a complete turn
        # on every such intake. Its other two doors both pay the collector.
        stock[P] += 1
        for phase, sites in enumerate(lanes):
            if phase:
                assert stock[P] in (1, 2)
                received.append(stock[P] - 1)
                stock[B] += int(mark == due)
            for i in sites:
                assert stock[i] <= 3
                n, stock[i] = stock[i], 0
                for _ in range(n):
                    k = hands[i]
                    hands[i] = (k + 1) % 3
                    v = doors[i][k]
                    if v not in (OUT, S):
                        stock[v] += 1
                    if i != B or k != 1:
                        continue
                    # Every allowed excursion clears before the next query.
                    assert not sent or mark - sent[-1] >= 3
                    j = len(sent)
                    sent.append(mark)
                    if bits[j]:
                        if previous is None:
                            lag = first_lag
                        else:
                            gap = j - previous
                            assert gap in (2, 3)
                            lag = 2 if gap == 2 else 1
                        due = mark + (1 if shorten else lag)
                        previous = j
    return bytes(received), tuple(sent)


@lru_cache(None)
def predict(core, issued, bits, shorten=False):
    ready = settled(core, issued)
    result, sent = stream(core, ready, bits, 1, shorten)
    if not shorten:
        other, _ = stream(core, ready, bits, 2, shorten)
        assert other == result
    return result, ready, sent
