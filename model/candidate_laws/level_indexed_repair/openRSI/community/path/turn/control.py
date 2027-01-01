"""Turn one pair at a time from a buyer's own two words and delivered dates."""

from functools import lru_cache
from itertools import combinations_with_replacement, product


def shift(x, k):
    k %= 8
    return x[k:] + x[:k]


def plus(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


@lru_cache(None)
def lag(x, y):
    (k,) = (k for k in range(0, 8, 2) if shift(x, k) == y)
    return k


@lru_cache(None)
def spend(k):
    """Cheapest nonnegative near and outer supplements for this residue."""
    return min(
        ((m, n) for m, n in product(range(8), repeat=2) if (m + 3 * n - k) % 8 == 0),
        key=sum,
    )


def want(role, peer):
    return peer[::-1] if role else peer


def sums(dates, j):
    return tuple(dates[i + 1] - dates[i] - 1 for i in range(j, j + 7))


def unordered(x, observed):
    choices = [shift(x, i) for i in range(8)]
    (pair,) = (
        p for p in combinations_with_replacement(choices, 2) if plus(*p)[:7] == observed
    )
    return tuple(sorted(pair))


def active(pair, opposite):
    """Prefer a first word with a common nonzero payment for either target."""

    def rank(x):
        universal = any(
            all(spend(lag(x, v))[side] for v in opposite) for side in range(2)
        )
        return (not universal, x in opposite, x)

    return tuple(sorted(pair, key=rank))


def signal(role, own, peer):
    """Which one unit to spend, if any, without knowing the partner's order."""
    if own[0] == own[1] or own != active(own, peer):
        return (0, 0, 0, 0)
    both = want(role, active(peer, own))[0]
    for side in range(2):
        if all(spend(lag(own[0], v))[side] for v in peer):
            return (1 - side, side, 0, 0)
    side = int(not spend(lag(own[0], both))[0] and own[0] != both)
    return (1 - side, side, 0, 0)


def changed(pair, dose):
    return tuple(
        shift(x, m + 3 * n) for x, m, n in zip(pair, dose[::2], dose[1::2], strict=True)
    )


def finish(role, own, unordered_peer, observed):
    (peer,) = (
        p
        for p in {unordered_peer, unordered_peer[::-1]}
        if plus(*changed(p, signal(1 - role, p, own)))[:7] == observed
    )
    return peer


def pay(role, own, peer, early):
    result = ()
    for j, (x, y) in enumerate(zip(own, want(role, peer), strict=True)):
        m, n = early[2 * j : 2 * j + 2]
        result += spend((lag(x, y) - m - 3 * n) % 8)
    return result


def read(role, slots, book, front, contact):
    """Stop at direct receipt contact, even when a later local entry is available."""
    groups = ([], [])
    dates = [None]
    issued = 0
    marks = iter(front)
    for event in book:
        if event < 3:
            issued += 1
            if issued % 3 == 0:
                for g in groups:
                    g.append(0)
        else:
            stamp = int(next(marks))
            branch = slots.index(event)
            if branch == 0:
                dates.append(stamp)
                if len(dates) == contact + 1:
                    assert issued == 3 * (contact - role)
                    return groups, dates
            elif issued:
                groups[branch - 1][-1] += 1
    raise AssertionError("Missing direct receipt")


def registered(pair):
    """A precedes B by two, or A replies at exchange 17 in the opposite pair."""
    a, b = pair
    if a == b:
        return pair
    if lag(a, b) == 4:
        assert a[1] + b[1] == 1
        return pair if a[1] else pair[::-1]
    return pair if lag(a, b) == 2 else pair[::-1]


def report(own, pair):
    if own[0] >= own[1]:
        return (0, 0, 0, 0)
    correction = pay(1, own, registered(pair), (0, 0, 0, 0))
    first = next(i for i, x in enumerate(correction) if x)
    return tuple(int(i == first) for i in range(4))


def decide(role, slots, book, front, turn, final, memory, enrolled=False):
    start = 96 * turn
    groups, dates = read(role, slots, book, front, start + (87 if final else 64))
    own = tuple(tuple(g[start + 15 : start + 23]) for g in groups)
    pair = unordered(own[0], sums(dates, start + 16))
    early = signal(role, own, pair) if turn == 0 else (0, 0, 0, 0)
    if enrolled and turn == 0:
        early = report(own, pair) if role else (0, 0, 0, 0)
    if not final:
        return early, memory
    seen = sums(dates, start + 80)
    if enrolled and turn == 0:
        if role:
            peer = registered(pair)
            assert seen == plus(*peer)[:7]
        else:
            (peer,) = (
                p
                for p in {pair, pair[::-1]}
                if plus(*changed(p, report(p, tuple(sorted(own)))))[:7] == seen
            )
    elif turn == 0:
        peer = finish(role, own, pair, seen)
    else:
        peer = memory
        assert pair == tuple(sorted(peer)) and seen == plus(*peer)[:7]
    return pay(role, own, peer, early), want(1 - role, own)
