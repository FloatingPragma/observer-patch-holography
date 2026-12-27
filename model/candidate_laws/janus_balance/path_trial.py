"""Check paths from their deliveries and reserve the last decision for a blind read."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, joint_trial, law, menu, odds_trial, path
from .exact import Q


def replay(level, seed, cut, books):
    near, dist, end = audit.shells(level)
    roles = {}
    for a, j, b in path.paths(level):
        check(a in near[j] and b in near[j] and dist[a][b] == 2)
        for h in (a, j, b):
            check(h not in roles)
            roles[h] = (a, j, b)
    check(len(books) == len(near))
    for h, log in enumerate(books):
        check(len(log) == end+2)
        a, j, b = roles.get(h, (-1, -1, -1))
        for t, entry in enumerate(log):
            inbound = tuple((k, books[k][t-1].reply) for k in near[h]) if t else ()
            copies = tuple((k, books[k][0].reply) for k in range(len(books)) if dist[h][k] == t)
            check((entry.tick, entry.received, entry.new) == (t, inbound, copies))
            if t > end:
                check(entry.reply is None)
                continue
            if (t == 0 and h in (a, j)) or (t == 1 and h in (b, j)):
                peer = (a if not t else b) if h == j else j
                rng = Random(f"Janus reversal/{seed+100000*t}/{h}")
                rng.randrange(1)
                page, bit, axes = joint_trial.opening(rng.randrange(12), rng.randrange(12), rng)
                x = bit*(2*Random(f"Janus path/{seed}/{j}/{t}").getrandbits(1)-1)
                check(entry.reply == (peer, (0, 1), (x, page[1], x, 1)))
                if h == j and not t:
                    first = bit
                    veto = min(axes) < 2 and (len(axes) == 1 or 4 <= max(axes) <= 5)
                continue

            def page_at(k, r):
                return books[k][r].reply.page

            prev = page_at(h, t-1) if t else None
            p = 0 if not t else network.pole(prev.q, prev.w)
            q = 0
            moved = False
            if t == 2 and h in roles:
                if h == j:
                    p = network.pole(4 if bit == first else 5, -first if veto else first)
                    q = 4 if page_at(j, 0).x == 1 else 5
                else:
                    p = network.pole(0, bit)
            if t == 3 and h == b:
                p = network.pole(1, prev.x)
            if t == 4 and h == j:
                p = network.pole(8, prev.x)
                choose = page_at(b, 1).x*page_at(j, 1).x*page_at(b, 3).w
                q = 9 if not cut and choose == -1 else 11
            if t == 5 and h == a:
                p = network.pole(7, prev.x)
                choose = page_at(a, 0).x*page_at(j, 0).x*page_at(j, 4).w
                q = 5 if choose == 1 else 7
                moved = True
            if moved:
                # Reflect each question projection in 0 without calling the turn.
                rows = tuple(menu.Outlet((q, sign), Q(1)/2, tuple(
                    sign*(2*menu.dot(q, 0)*menu.dot(0, u)-menu.dot(u, q))/(2*menu.H)
                    for u in menu.AXES)) for sign in (1, -1))
                table = law.certified(rows)
            else:
                table = menu.sharp(q)
            ticket = Random(f"Janus balance/{seed}/{h}/{t}")
            peer = near[h][ticket.randrange(3)]
            k = audit.sample(table.masses, ticket)
            positive = network.side(p, menu.AXES[k]) > 0
            x = (2*(ticket.getrandbits(64) & 1)-1)*(1 if positive else -1)
            slots = [audit.sample(slot[k], ticket) for slot in (table.plus, table.minus)]
            w = 1-2*slots[int(not positive)]
            request = law.JOINT if moved else (q, 1)
            check(entry.reply == (peer, request, (x, q, w*x, w)))


def scores(book, receiver, sender):
    a = odds_trial.pages(book, receiver)
    b = odds_trial.pages(book, sender)
    c = [row.reply.page for row in book[:6]]
    left = a[0].x*c[0].x
    right = c[1].x*b[1].x
    u, y, v = a[2].w, c[2].w, b[2].w
    quiet = (u, y, v, u*v, left*u*y, right*v*y)
    tau, lam = b[2].x, b[3].w
    gamma, beta = c[3].x, c[4].w
    sigma, w = a[4].x, a[5].w
    z = sigma*gamma*left*right*w
    return c[2].q, quiet, (tau*lam, gamma*beta, gamma*right*lam*beta, sigma*w,
                           sigma*left*beta*w, z*lam, z*tau)


def collect(level, cut):
    start = 19000000+level*10000+cut*1000
    sha = sha256()
    counts = Counter()
    paths = path.paths(level)
    for seed in range(start, start+128):
        books = path.settle(level, seed, seed % 3, cut)
        if seed == start:
            for order in range(3):
                check(books == path.settle(level, seed, order, cut))
        replay(level, seed, cut, books)
        sha.update(bytes.fromhex(digest(books)))
        first, last = [{h: v for row in log for h, v in row.new} for log in (books[0], books[-1])]
        check(len(first) == len(books) and first == last)
        for a, j, b in paths:
            for h in (a, b):
                check(odds_trial.pages(books[j], h) == [r.reply.page for r in books[h][:-1]])
                check(odds_trial.pages(books[h], j) == [r.reply.page for r in books[j][:-1]])
            q, quiet, moved = scores(books[j], a, b)
            counts.update((q, i, v) for i, v in enumerate(quiet))
            counts.update((0, i, v) for i, v in enumerate(moved))

    def cells(q):
        return [[counts[q, i, s] for s in (-1, 1)] for i in range(6 if q else 7)]

    return dict(start=start, size=128, cut=cut, homes=len(books), paths=len(paths),
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), at4=cells(4), at5=cells(5), fresh=cells(0))


if __name__ == "__main__":
    print(json.dumps([collect(i, cut) for i in (0, 1) for cut in (False, True)], indent=2))
