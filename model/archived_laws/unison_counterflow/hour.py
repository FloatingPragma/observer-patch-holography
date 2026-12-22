"""What is the weight if the subcontact timer and hand are never shown?"""

import numpy as np
from .node import obs, Band, E, require


def work(g, h):
    # At most two edges see the packet in a span. Rounded equality
    # of gains need not imply silence, so retain the two largest bounds.
    changed = np.where(g != h)[0]
    require(len(changed) <= 2, "single vertex")
    amount = sum(
        (float(g[k]) - float(h[k])) * (float(g[k]) + float(h[k])) / 2 for k in changed
    )
    bounds = E * (np.abs(g) + np.abs(h) + E)
    return obs(amount, sum(sorted(bounds)[-2:]) + 1.0e-10)


def leg(mu, w, z):
    p = (w * (2 * mu + w)).root()
    r = (z * (2 * mu + z)).root()
    return (2 * mu + w + z) / (p + r)


def infer(x, y, pre, middle, end, duration):
    # Opposite corners bound the time. Each leg ratio is coth of
    # half the sum of endpoint rapidities, increasing in mass and
    # decreasing in either energy excess above rest.
    def upper(m):
        a, b, c = Band(pre.l), Band(middle.l), Band(end.l)
        return (x * leg(m, a, b) + y * leg(m, b, c)).h

    def lower(m):
        a, b, c = Band(pre.h), Band(middle.h), Band(end.h)
        return (x * leg(m, a, b) + y * leg(m, b, c)).l

    if x.h + y.h >= duration:
        return None

    def solve(fn, take_upper):
        a, b = 0.0, 1.0
        while fn(b) <= duration:
            b *= 2
            if b > 1.0e6:
                return None
        for _ in range(45):
            c = 0.5 * (a + b)
            if fn(c) < duration:
                a = c
            else:
                b = c
        return b if take_upper else a

    l = solve(upper, False)
    r = solve(lower, True)
    if r is not None and l is not None:
        return Band(l, r)
    return None


def turns(near, marks, unit, y, g, h, i, j):
    # No per-arm powers, phase, contact shares, break counts or
    # momentum sign. Balanced preparation, two calibrated marks.
    ports = {frozenset((a, b)): c for c, (a, b) in enumerate(zip(i, j))}
    total = Band(0)

    for s in range(len(y)):
        pre = total
        total = total + work(g[s], h[s])
        if s < 2:
            continue
        old = set(np.flatnonzero(y[s - 1] > 0))
        new = set(np.flatnonzero(y[s] > 0))
        shared = old & new
        if not (len(old) == len(new) == 2 and len(shared) == 1):
            continue
        who = shared.pop()
        source = (old - {who}).pop()
        target = (new - {who}).pop()
        c = ports[frozenset((source, who))]
        k = ports[frozenset((who, target))]
        duration, rem = divmod(int(marks[s, who] - marks[s - 1, who]), int(unit[who]))
        require(not rem and duration == 1, "echo elapsed")
        yield s, None
        x = obs(y[s - 1, source])
        z = obs(y[s, target])
        # These are already in the direction of motion and include
        # the charge sign. Voltage difference determines the sign.
        ga = obs(g[s, c])
        ha = obs(h[s, c])
        gb = obs(g[s, k])
        hb = obs(h[s, k])
        if abs((ga - ha).mid()) <= 2 * E or abs((gb - hb).mid()) <= 2 * E:
            continue
        require(
            abs(abs((ga - ha).mid()) - x.mid()) <= 3 * E
            and abs(abs((gb - hb).mid()) - z.mid()) <= 3 * E,
            "unit balance",
        )
        fi = ga if (ga - ha).l > 0 else -ga
        fo = gb if (gb - hb).l > 0 else -gb
        middle = pre + (ga - ha) * (ga + ha) / 2
        # The available slack bounds the furthest possible reversal.
        slack = (duration - x - z) / 2
        require(slack.h >= 0, "reach")
        if slack.l <= 0:
            continue
        behind = pre - slack * (fi + slack / 2)
        beyond = middle + (z + slack) * (fo - (z + slack) / 2)
        if min(behind.l, middle.l, beyond.l, pre.l, total.l) <= 0:
            continue
        # The previous readings pick the next edge by cyclic order.
        sense = 1 if i[k] == who else -1
        q = sense * (1 if g[s, k] > h[s, k] else -1)
        require(
            abs(g[s, c] - h[s, c] - (q if i[c] == source else -q) * x.mid()) <= 3 * E,
            "consistent sign",
        )
        old = list(near[who])
        new = list(near[target])
        ahead = new[(new.index(who) + old.index(source) - old.index(target)) % 3]
        dest = ports[frozenset((target, ahead))]
        way = 1 if i[dest] == target else -1
        yield s, (
            pre,
            middle,
            total,
            x,
            z,
            source,
            who,
            target,
            k,
            dest,
            q * sense,
            q * way,
            ahead,
        )


def weigh(events, marks):
    count = clean = strong = bounded = 0
    common = None
    example = None
    for s, hit in events:
        if hit is None:
            count += 1
            continue
        pre, middle, total, x, z, source, who, target = hit[:8]
        duration = 1
        clean += 1
        mu = infer(x, z, pre, middle, total, duration)
        if mu is None:
            continue
        bounded += 1
        common = mu if common is None else common.common(mu)
        if mu.l > 0 and mu.width() < 0.02:
            strong += 1
            if example is None:
                example = dict(
                    home=int(who),
                    arrival=int(source),
                    leaving=int(target),
                    marks=[int(marks[s - 1, who]), int(marks[s, who])],
                    motion=[x.mid(), z.mid()],
                    energy=[pre.mid(), middle.mid(), total.mid()],
                    mass=mu.values(),
                )
    return dict(
        possible=count,
        clean=clean,
        bounded=bounded,
        strong=strong,
        weight=common.values() if common else None,
        example=example,
    )
