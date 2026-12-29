"""Audit the four-home experiment using alternate coordinates and 256-bit cuts."""

from functools import cache
from random import Random

from flint import arb, ctx

from ..janus import network
from ..janus_exchange.audit import check
from . import audit, four, joint_trial, law, menu
from .odds_replay import certified


@cache
def probabilities():
    with ctx.workprec(256):
        g = 1/arb(5).sqrt()
        h, s = g.atanh(), (1+g)/2
        norm = (2*h).cosh()+h.cosh()
        a = arb(3).sqrt()*(2*h).sinh()/(2*norm)
        b = ((2*h).sinh()/2+h.sinh())/norm
        d = ((2*h).cosh()-h.cosh())/norm
        e = ((2*h).sinh()/2-h.sinh())/norm
        x = (a-((d-a*a)*(1-s)/s).sqrt())/(1-s).sqrt()
        y = (a-s*(1-s).sqrt()*x)/((1-s)*s.sqrt())
        return (s, (1+x)/2, (1+y)/2, (1+b/(s*s))/2, (1-e/(1-s)**2)/2)


def port(seed, edge, near, outer, inner, tied):
    def draw(label, index):
        rng = Random(f"Janus rectangle/{seed}/{edge}/{label}")
        return 1-2*certified(rng, (probabilities()[index],))

    xy = draw("rectangle", 0) > 0
    x = outer*draw("second" if not near and not tied else "first", 1 if xy else 2)
    if not near:
        inner *= draw("cross", 3 if xy else 4)
    if xy:
        return 4+int(x < 0)+2*int(inner < 0)
    return 2*int(x > 0)+int(outer*inner < 0)


def projections(role, k, sign):
    # Recover the frame from native contrasts rather than the reset table.
    g = 1/arb(5).sqrt()
    u, v = ((1+g)/2).sqrt(), ((1-g)/2).sqrt()
    t = k*arb.pi()/5
    sin, cos = t.sin_cos()
    axis = 2*arb.pi()/5
    a = cos**3
    b = arb(3).sqrt()*sin*cos*cos
    f = sin**2*(1+2*cos*cos).sqrt()
    j = (1-a*a).sqrt()

    def contrast(p):
        def dot(q):
            return network.side(p, q)*(arb(1) if p in (q, network.opp[q]) else g)

        x, y = (dot(4)-dot(5))/(2*v), (dot(4)+dot(5))/(2*u)
        z = (dot(0)-dot(1))/(2*v)
        if role in ("X", "Y", "Z"):
            return dict(X=x, Y=y, Z=z)[role]
        if role == "far":
            return (arb(3).sqrt()*cos*y+sign*sin*z)/(1+2*cos*cos).sqrt()
        if role == "near":
            return (b*x-sign*f*z)/j
        check(role == "end")
        if p == 0:
            return g
        if p == network.opp[0]:
            return -g
        ring = network.frames.R[0]
        pole = p if p in ring else network.opp[p]
        phase = ring.index(pole)*axis
        return (1 if pole == p else -1)*(1+4*(a*phase.cos()+sign*j*phase.sin()))/5

    return [contrast(p) for p in menu.AXES]


@cache
def distribution(probe):
    with ctx.workprec(256):
        currents = [x/(1+arb(5).sqrt()) for x in projections(*probe)]
        spare = (1-sum(map(abs, currents)))/6
        check(spare > 0)
        weights = [abs(c)+spare for c in currents]
        return ([sum(weights[:i]) for i in range(1, 6)],
                [[(w+side*c)/(2*w) for c, w in zip(currents, weights, strict=True)]
                 for side in (1, -1)])


def reply(seed, h, t, neighbours, p, q=0, probe=None):
    rng = Random(f"Janus balance/{seed}/{h}/{t}")
    peer = neighbours[rng.randrange(3)]
    if probe:
        cuts, sides = distribution(probe)
        index = certified(rng, cuts)
        mask = 2*(rng.getrandbits(64) & 1)-1
        choices = [certified(rng, (row[index],)) for row in sides]
    else:
        table = menu.sharp(q)
        index = audit.sample(table.masses, rng)
        mask = 2*(rng.getrandbits(64) & 1)-1
        choices = [audit.sample(row[index], rng) for row in (table.plus, table.minus)]
    axis = menu.AXES[index]
    positive = p == axis or p in network.frames.R[axis]
    x = mask if positive else -mask
    w = 1-2*choices[int(not positive)]
    return peer, (law.JOINT if probe else (q, 1)), (x, q, x*w, w)


def inspect(level, seed, arm, books):
    near, distances, end = audit.shells(level)
    check(len(books) == len(near))
    replays = {}

    def page(h, t):
        return books[h][t].reply.page

    def opening(h, other, t):
        rng = Random(f"Janus reversal/{seed+100000*t}/{h}")
        rng.randrange(1)
        raw, bit, _ = joint_trial.opening(rng.randrange(12), rng.randrange(12), rng)
        key = min(h, other)
        mask = 2*Random(f"Janus four/{seed}/{t}/{key}").getrandbits(1)-1
        replays[h, t] = other, (0, 1), (mask*bit, raw[1], mask*bit, 1)
        return bit

    def post(h, t, value):
        replays[h, t] = reply(seed, h, t, near[h], network.pole(0, value))

    def probe(h, t, p, kind, k, sign, q=1):
        replays[h, t] = reply(seed, h, t, near[h], p, q, (kind, k, sign))

    used = set()
    for a, b, c, d in four.paths(level):
        check(distances[a][d] == 3 and b in near[a] and c in near[b] and d in near[c])
        check(used.isdisjoint((a, b, c, d)))
        used.update((a, b, c, d))
        for h, j in ((a, b), (d, c)):
            post(h, 2, opening(h, j, 0))
            outer = opening(j, h, 0)
            inner = opening(j, b if j == c else c, 1)
            p = port(seed, min(b, c), j == b, outer, inner, arm == "tied")
            setting = (seed//3) % 3
            probe(j, 2, p, "XYZ"[setting], 0, 1, (2, 4, 11)[setting])
            post(j, 3, page(j, 0).x*page(h, 0).x*page(h, 2).w)
        left = page(a, 0).x*page(b, 0).x
        middle = page(b, 1).x*page(c, 1).x
        right = page(c, 0).x*page(d, 0).x
        post(b, 4, left)
        if not level:
            continue
        for k, t in enumerate((3, 7), 1):
            tau, gamma = page(d, t-1).x, page(c, t).x
            delta, sigma = page(b, t+1).x, page(a, t+2).x
            lam, beta = page(d, t).w, page(c, t+1).w
            chi, w = page(b, t+2).w, page(a, t+3).w
            replays[d, t] = reply(seed, d, t, near[d], network.pole(1, tau))
            probe(c, t+1, network.pole(11, gamma), "far", k, 1 if arm == "cut" else right*lam)
            probe(b, t+2, network.pole(11, delta), "near", k, middle*beta)
            probe(a, t+3, network.pole(7, sigma), "end", k, left*chi)
            post(c, t+3, right*lam)
            post(c, t+4, right*tau)
            post(b, t+4, sigma*w)

    verify(books, near, distances, end, replays, post)


def verify(books, near, distances, end, replays, post):
    check(len(books) == len(near))
    for h, log in enumerate(books):
        check(len(log) == end+2)
        for t, entry in enumerate(log):
            inbound = tuple((k, books[k][t-1].reply) for k in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(books)) if distances[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if (h, t) not in replays:
                post(h, t, 1)
            check(entry.reply == replays[h, t])
