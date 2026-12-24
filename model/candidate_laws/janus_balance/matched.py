"""An equal frequency test for two histories that agree on every mixed fringe."""

from hashlib import sha256
import json
from random import Random

from ..janus import network
from ..janus_exchange.audit import check, digest
from ..janus_exchange.law import settle_pages
from . import audit, clock, law
from .exact import Q
from .fringe import response

P = tuple(Q(k) / 32 for k in (1, 5, 10, 10, 5, 1))
TURN = (13125, 6479, 0, 0, 6479, 13125)
SECOND = frozenset(b for s, a, b in clock.GROUPS)
START = tuple(4 if h in clock.ROLES else 0 for h in range(20))


def pairs(rival):
    for i, p in enumerate(P):
        flipped = p * TURN[i] / 13125 if rival else Q()
        yield i, i, p - flipped
        yield i, 5 - i, flipped


def expectation(rival, first, second, *, matched=False):
    return sum(
        p * response(i - first)[int(matched)] * response(j - second)[1]
        for i, j, p in pairs(rival)
    )


def index(seed, h):
    return Random(f"Clock counterpart/{seed}/{h}").randrange(13125)


def settle(seed, rival, order):
    counts = dict.fromkeys(clock.ROLES, 0)
    draws = {h: index(seed, h) for h in SECOND}

    def write(h, r, old, heard, neighbours):
        direction = START[h] if not r else network.pole(old.page.q, old.page.w)
        request = setting = None
        if h in clock.ROLES:
            source = clock.ROLES[h][0]
            if r and heard[source].page.w < 0:
                counts[h] += 1
            n = counts[h]
            if rival and h in SECOND and draws[h] < TURN[n]:
                n = r - n
            setting = clock.register(clock.at(1, n - 2))
            request = law.JOINT
        slot, request, draw = law.ticket(seed, h, r, request, setting)
        return law.service(0, h, neighbours[slot], direction, request, draw, setting)

    return settle_pages(0, order, write, law.relay)


def replay(seed, rival, books):
    def instrument(h, r, book):
        if h not in clock.ROLES:
            return None, None
        source, side, _ = clock.ROLES[h]
        bits = [dict(entry.received)[source].page.w for entry in book[1 : r + 1]]
        count = bits.count(-1)
        if (
            rival
            and side == 1
            and (count in (0, 5) or (count in (1, 4) and index(seed, h) < 6479))
        ):
            count = bits.count(1)
        return law.JOINT, clock.register(clock.at(1, count - 2))

    check(audit.independent(0, seed, START, books, protocol=instrument) == 5)


def block(rival):
    base = 14199000 if rival else 14198000
    sha = sha256()
    sums = [0] * 6
    for seed in range(base, base + 512):
        books = settle(seed, rival, seed % 3)
        replay(seed, rival, books)
        sha.update(bytes.fromhex(digest(books)))
        for k, (s, a, b) in enumerate(clock.GROUPS):
            source = books[s]
            sums[k] += clock.read((source[-2].received, source[-1].received), a, b)[2]
    return dict(rival=rival, seed=base, books=512, sums=sums, sha256=sha.hexdigest())


def survey():
    return dict(
        atlas=network.levels()[0][1].mesh[0]["native_sha256"],
        blocks=[block(x) for x in (False, True)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
