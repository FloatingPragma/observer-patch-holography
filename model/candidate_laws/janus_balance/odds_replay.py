"""Audit the delivered record with Cartesian coordinates and separate decision tests."""

from functools import cache
from random import Random

from flint import arb, ctx

from ..janus import network
from ..janus_exchange.audit import check
from . import audit, joint, joint_trial, law, menu, odds


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rotated(code, count, transverse=False):
    """Build Cartesian coordinates independently, oriented by the first triple."""
    g = 1/arb(5).sqrt()
    s = (1+g)/2
    b = (1-g*g).sqrt()
    y = (g*g-g)/b
    z = (1-g*g-y*y).sqrt()

    def axis(p):
        def match(q):
            a = 1 if p in (q, network.opp[q]) else g
            return a if q == p or p in network.frames.R[q] else -a

        x0 = match(0)
        x1 = (match(1)-g*x0)/b
        return (x0, x1, (match(4)+g*x0-y*x1)/z)

    mean = ([(a+b)/2 for a, b in zip(axis(4), axis(5))] if not code else
            [s*a+(1-s)*b for a, b in zip(axis(1), axis(code))])
    r = dot(mean, mean).sqrt()
    normal = [x/r for x in mean]
    base = axis(5 if code else 0)
    if transverse:
        perp = [base[i-2]*normal[i-1]-base[i-1]*normal[i-2] for i in range(3)]
        norm = dot(perp, perp).sqrt()
        base = [x/norm for x in perp]
    angle = 2*count*r.atanh()
    c, t = angle.cos(), angle.sin()
    point = []
    for i in range(3):
        cross = normal[i-2]*base[i-1]-normal[i-1]*base[i-2]
        point.append(c*base[i]+(1-c)*dot(normal, base)*normal[i]+t*cross)
    check(dot(point, point).contains(1))
    return [dot(axis(j), point) for j in menu.AXES]


@cache
def distribution(code, count, transverse=False):
    with ctx.workprec(256):
        flows = [x/(2*(1+arb(5).sqrt())) for x in rotated(code, count, transverse)]
        free = (arb(1)/2-sum(map(abs, flows)))/6
        check(free > 0)
        loads = [free+abs(f) for f in flows]
        return ([2*sum(loads[:i]) for i in range(1, 6)],
                [[(a+j*f)/(2*a) for a, f in zip(loads, flows)] for j in (1, -1)])


def certified(rng, cuts):
    # No prefix in this batch needs a second word. Reject an unresolved replay.
    t = rng.getrandbits(64)
    with ctx.workprec(256):
        for i, cut in enumerate(cuts):
            if t+1 <= cut*2**64:
                return i
            check(t >= cut*2**64)
    return len(cuts)


def inspect(level, seed, books, *, transverse=False, reverse=False):
    near, dist, end = audit.shells(level)
    links = odds.partners(level)
    check(len(books) == len(near))
    for h, log in enumerate(books):
        peer = links[h]
        check(peer in near[h] and links[peer] == h)
        check(len(log) == end+2)
        for t, entry in enumerate(log):
            inbound = tuple((k, books[k][t-1].reply) for k in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(books)) if dist[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if t == 0:
                rng = Random(f"Janus reversal/{seed}/{h}")
                j = near[h][rng.randrange(3)]
                p, q = rng.randrange(12), rng.randrange(12)
                page, bit, axes = joint_trial.opening(p, q, rng)
                check(entry.reply == (j, (0, 1), page))
                color = 4 if page[0] < 0 else 7
                reject = axes[0] < 2 and (len(axes) == 1 or 4 <= axes[-1] <= 5)
                reset = (4 if bit > 0 else 5, color if reject else 1)
                continue

            rng = Random(f"Janus balance/{seed}/{h}/{t}")
            j = near[h][rng.randrange(3)]
            count = 0
            if t == 1:
                source = Random(f"Janus test axis/{seed}/{h}")
                q = joint.TURNS[log[0].reply.page.q][4+source.randrange(2)]
                p = source.randrange(12)
            else:
                d = -log[1].reply.page.w
                if t <= 3:
                    p = network.pole(reset[t-2], d)
                    q = 4 if t == 2 else 1
                else:
                    prev = log[t-2].reply.page
                    p = prev.q if prev.w > 0 else network.opp[prev.q]
                    q = 0 if t % 2 == 0 else 5
                    count = d*sum(log[k-1].reply.page.x != dict(log[k].received)[peer].page.x
                                  for k in range(6, t+1, 2))
            cross = transverse and t in (10, 11)
            if count or cross:
                if reverse and q == 5:
                    count = -count
                cuts, sides = distribution(color if t % 2 else 0, count, cross)
                index = certified(rng, cuts)
            else:
                table = menu.sharp(q)
                index = audit.sample(table.masses, rng)
            sign = 2*(rng.getrandbits(64) & 1)-1
            if count or cross:
                choices = [certified(rng, (row[index],)) for row in sides]
            else:
                choices = [audit.sample(slot[index], rng) for slot in (table.plus, table.minus)]
            u = menu.AXES[index]
            positive = p == u or p in network.frames.R[u]
            w = 1-2*choices[0 if positive else 1]
            x = sign if positive else -sign
            request = law.JOINT if t >= 6 else (q, 1)
            check(entry.reply == (j, request, (x, q, x*w, w)))
