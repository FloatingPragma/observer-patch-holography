"""Two local sharp readings using the existing comparisons at the same opening."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from ..janus_exchange.law import settle_pages
from . import clock, joint, law, menu, reversal_trial


def directions(bit, axes, coupled):
    # Both maps use the same test axes as the opening comparison.
    a = 4 if bit > 0 else 5
    if coupled and bit > 0:
        return a, 1
    if len(axes) == 1:
        reject = axes[0] in ((0, 1, 4, 5) if coupled else (0, 1))
    else:
        reject = axes[0] in (0, 1) and axes[1] in ((4, 5, 8, 9) if coupled else (4, 5))
    return a, 7 if reject else 1


def opening(level, seed, h, neighbours, coupled, *, orientation=None):
    rng = Random(f"Janus reversal/{seed}/{h}")
    peer = rng.choice(neighbours)
    p, q = rng.randrange(12), rng.randrange(12)
    axes = []

    def compare(v):
        axes.append(v)
        return network.side(q, v)

    tag, bit = joint.comparison(lambda u: network.side(p, u), compare, rng)
    ports = directions(bit, axes, coupled)
    if orientation is None:
        orientation = 1 if rng.getrandbits(1) else -1
    elif orientation not in (-1, 1):
        raise ValueError("Expected a sign")
    mask = bit*orientation
    return joint.post(level, h, peer, (0, 1), tag, mask), ports


def settle(seed, order, coupled):
    pending = {}

    def write(h, t, old, heard, neighbours):
        if not t:
            reply, pending[h] = opening(1, seed, h, neighbours, coupled)
            return reply

        def ask(p, request=None, table=None):
            slot, selected, draw = law.ticket(seed, h, t, request, table)
            return law.service(1, h, neighbours[slot], p, selected, draw, table)

        if t == 1:
            turn = joint.TURNS[old.page.q]
            rng = Random(f"Janus test axis/{seed}/{h}")
            k = rng.choice((4, 5))
            reply = ask(rng.randrange(12), (turn[k], 1))
            a, b = pending[h]
            d = -reply.page.w
            pending[h] = network.pole(a, d), network.pole(b, d), old.page.x
            return reply
        if t in (2, 3):
            a, b, mask = pending[h] if t == 2 else pending.pop(h)
            p, j, word = (a, 1, (0, 1)) if t == 2 else (b, 8, (0, 1, 8))
            if mask > 0:
                return ask(p, (j, 1))
            return ask(p, law.JOINT, clock.register(clock.change(menu.sharp(j).outlets, word)))
        return ask(network.pole(old.page.q, old.page.w))

    return settle_pages(1, order, write, law.relay)


def audit_choice(coupled):
    def instrument(log, t, bit, axes):
        small = {0, 1}
        if len(axes) == 1:
            blocked = axes[0] not in ((8, 9) if coupled else (4, 5, 8, 9))
        else:
            blocked = len(small.intersection(axes)) == 1 and (coupled or max(axes) < 8)
        if coupled and bit > 0:
            blocked = False
        k = (4+int(bit < 0)) if t == 2 else (7 if blocked else 1)
        p = network.pole(k, -log[1].reply.page.w)
        j = 1 if t == 2 else 8
        if log[0].reply.page.x > 0:
            return p, (j, 1), menu.sharp(j)
        word = (0, 1, 8)[:t]
        return p, law.JOINT, law.certified(clock.change(menu.sharp(j).outlets, word))
    return instrument


def products(books):
    left, right = [{h: v for entry in log for h, v in entry.new} for log in (books[0], books[79])]
    check(len(left) == 80 and left == right)
    for h, opening in left.items():
        reader = books[opening.peer]
        first, a, b = [dict(reader[t].received)[h] for t in (2, 3, 4)]
        turned = opening.page.x < 0
        check((a.page.q, b.page.q) == (1, 8))
        check((a.request == law.JOINT) == (b.request == law.JOINT) == turned)
        d = -first.page.w
        x, y = d*a.page.w, d*b.page.w
        yield from enumerate((x, y, x*y), start=3*turned)


def collect(coupled):
    counts = Counter()
    sha = sha256()
    start = 18700000+coupled*10000
    for seed in range(start, start+192):
        books = settle(seed, seed % 3, coupled)
        if seed == start:
            for order in range(3):
                check(books == settle(seed, order, coupled))
        reversal_trial.inspect(1, seed, books, False, pair=audit_choice(coupled))
        counts.update(products(books))
        sha.update(bytes.fromhex(digest(books)))
    return dict(coupled=coupled, start=start, sha256=sha.hexdigest(),
                signs=[[counts[i, a] for a in (-1, 1)] for i in range(6)])


if __name__ == "__main__":
    print(json.dumps([collect(arm) for arm in (False, True)], indent=2))
