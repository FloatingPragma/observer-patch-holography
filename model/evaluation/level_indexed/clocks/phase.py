"""An additional phase message on the existing paid contacts.

Local updates see only debit events, the marks carried by actual intakes
and the register's own lane. No callback on an empty service.
"""

from .books import dependencies


def period_bound(near):
    """Sufficient modulus for a fixed chart with no later injections."""
    bounds = []
    for i in range(len(near)):
        d, queue = {i: 0}, [i]
        for u in queue:
            for v in near[u]:
                if v < len(near) and v not in d:
                    d[v] = d[u]+1
                    queue.append(v)
        bounds.append(sum(3**r-1 for r in d.values()) + max(d.values()) + 2)
    return max(bounds)


def relay(books, source, cap=18, *, period=None):
    """Private readouts in any compatible event order.

    With a period, each message contains only the residue. The receiver
    counts locally past wraps. Otherwise retain just a saturated count.
    """
    phase = [-1]*len(books)
    count = [3]*len(books)
    marks = {}
    for i, k in dependencies(books, source).static_order():
        if books[i][k][1] < 0:
            sender = marks[source[i, k]]
            carry = int(i % 2 == 0)
            if period is None:
                value = min(cap, sender + carry)
                if count[i] == 0:
                    assert value == phase[i]
            else:
                message = sender % period
                floor = phase[i] + int(count[i] != 0)
                value = floor + (message + carry - floor) % period
                if count[i] == 0:
                    assert value == phase[i]
            phase[i], count[i] = value, 0
        else:
            if count[i] == 3:
                phase[i] += 1
                if period is None:
                    phase[i] = min(cap, phase[i])
                count[i] = 0
            marks[i, k] = phase[i]
            count[i] += 1
    return marks


def compare(x, y, cap=18):
    """For two issuers in one lane return their batch order, or abstain."""
    if x == y == cap:
        return None
    return (x > y) - (x < y)
