"""What one full-degree receiver can read. No graph outside its own doors."""

from fractions import Fraction as F
from itertools import combinations
from math import lcm


def totals(log):
    return [log.count(k) for k in range(3)], [log.count(k) for k in range(3, 6)]


def calibrate(home, source, neighbours, probes):
    """Logs use local outgoing door numbers 0..2 and the same doors +3 for intake."""
    assert len(set(neighbours)) == 3 and source in neighbours and home not in neighbours
    assert set(probes) == {home, *neighbours} - {source}
    sent, received = totals(probes[home])
    assert len(set(sent)) == 1
    dose = sum(sent)-sum(received)
    assert dose > 0
    j = {(home, home): F(sent[0], dose)}
    for i, u in enumerate(neighbours):
        j[home, u] = j[u, home] = F(received[i], dose)
    for v in neighbours:
        if v == source:
            continue
        sent, received = totals(probes[v])
        assert len(set(sent)) == 1 and sum(sent) == sum(received)
        for i, u in enumerate(neighbours):
            value = j[home, v]*F(received[i], sent[0])
            assert j.get((u, v), value) == value
            j[u, v] = j[v, u] = value
    j[source, source] = 3*j[home, source]-sum(j[source, v] for v in neighbours if v != source)
    for u in [home, *neighbours]:
        assert sum(j[u, v] for v in neighbours) == 3*j[u, home]-int(u == home)
    return j


def forecast(j, c, s, doors, workers):
    # Condition on one full turn at s. Eliminate its column locally.
    w = {v: j[v, s]/j[s, s] for v in [c, *doors]}

    def b(x, y):
        return j[x, y]-w[x]*j[s, y]

    k = [[int(u == v)-b(c, c)+b(c, v)+b(u, c)-b(u, v) for v in doors] for u in doors]
    assert all(sum(row) == 0 for row in k)
    current = [w[c]-w[u] for u in doors]
    assert sum(current) == 0
    return dict(rate=3*w[c], current=current, k=k,
                clock2=6*(workers-1)*(2*b(c, c)-F(1, 3)),
                flow2=F(4*(workers-1), 3))


def marks(log, side):
    # Prefix just before the named receipt. The two endpoint credit
    # differences are unchanged if both are read just after it.
    credit = 0
    flux = [0]*3
    for op in log:
        if op == 3+side:
            yield credit, tuple(flux)
        if op < 3:
            flux[op] += 1
        else:
            flux[op-3] -= 1
            credit += 1


def spread(credits, rate):
    p, q = rate.as_integer_ratio()
    z = [q*h-i*p for i, h in enumerate(credits)]
    return F(max(z)-min(z), q)


def hull(points):
    def chain(stream):
        stack = []
        for x, y in stream:
            while len(stack) >= 2:
                (a, b), (u, v) = stack[-2:]
                if (u-a)*(y-b) > (v-b)*(x-a):
                    break
                stack.pop()
            stack.append((x, y))
        return stack

    row = sorted(set(points))
    if len(row) <= 1:
        return row
    return chain(row)[:-1]+chain(reversed(row))[:-1]


def diameter(flux, prediction):
    # The third current is fixed by conservation for separated trips.
    p, q, _ = prediction["current"]
    scale = lcm(p.denominator, q.denominator)
    u, v = int(scale*p), int(scale*q)
    vertices = hull((scale*x-i*u, scale*y-i*v) for i, (x, y, _) in enumerate(flux))
    k = prediction["k"]
    a, b, d = k[0][0], k[0][1], k[1][1]
    det = a*d-b*b
    assert a > 0 and det > 0
    return max((d*(x-t)**2 - 2*b*(x-t)*(y-z) + a*(y-z)**2
                for (x, y), (t, z) in combinations(vertices, 2)), default=F(0))/(scale**2*det)


def integer_band(m, r2):
    """All integers h with (h-m)^2 <= r2. Use exact comparisons at both ends."""
    low = high = m.numerator // m.denominator
    assert r2 >= 1
    while (low-1-m)**2 <= r2:
        low -= 1
    while (high+1-m)**2 <= r2:
        high += 1
    return low, high


def transfer(gap, start, target):
    """Only a measured credit difference and two calibrations. No ordinal."""
    r, a = start["rate"], start["clock2"]
    first, last = integer_band(gap/r, a/r**2)
    assert first > 0
    s, b = target["rate"], target["clock2"]
    return integer_band(first*s, b)[0], integer_band(last*s, b)[1]
