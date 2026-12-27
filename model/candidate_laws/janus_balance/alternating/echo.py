"""Two return sequences using the same alternating comparison in native frames."""

from functools import cache
from random import Random

from ...janus import law as janus, network
from ...janus_exchange.law import settle_pages
from .. import law as balance, return_rule, sign_channel
from . import law

IDENTITY = tuple(network.ports)
FLIP, = (u for u in network.frames.turns
         if u[5] == network.opp[5] and u[7] == network.opp[7])
FACES = ((0, 10, 11), (2, 4, 11))


@cache
def frame(hand, index):
    u = IDENTITY
    if index % 4 >= 2:
        dest = network.frames.R[0][hand+1]
        u, = (s for s in network.frames.turns if s[0] == 0 and s[1] == dest)
    return tuple(u[k] for k in FLIP) if index % 2 else u


def rechart(v, u):
    return tuple(law.inner(v, law.direction(u.index(k))) for k in return_rule.PORTS)


@cache
def transfer(v, u, sign, forward):
    local = rechart(v, tuple(u.index(k) for k in network.ports))
    return rechart(law.step(local, sign, forward), u)


@cache
def prefix(hand, products):
    """Only sealed products enter. A mismatch ends the weak comparisons."""
    if not products:
        return law.direction(1)
    k = len(products)-1
    if k % 2 and products[k] != products[k-1]:
        return None
    return transfer(prefix(hand, products[:-1]), frame(hand, k), products[k], k % 2 == 0)


@cache
def ticket(v, request):
    q, flag = request
    if flag == 1:
        direction = law.direction(q)
    else:
        u, = {f for h in range(2) for i in range(4)
              if (f := frame(h, i))[5] == q}
        direction = rechart(law.M, u)
    return sign_channel.compile_reply((1+law.inner(v, direction))/2)


def exchange(level, seed, h, j, history):
    n = len(history)
    hand = int((h > j) ^ bool(n % 2))
    stop = 4*(level+1)
    rng = Random(f"Janus echo/{level}/{seed}/{h}/{j}/{n}")
    v = None
    if n <= stop and (not n or history[-1].request[1] < 0):
        v = prefix(hand, tuple(r.page.w for r in history))
    if v is not None and n < stop:
        request = frame(hand, n)[5], -1
    else:
        if v is None:
            last = history[-1].page
            v = law.direction(network.pole(last.q, last.w))
        q = history[-1].page.q
        if n == stop:
            q = 1 if level or rng.getrandbits(1) else rng.choice(FACES[hand])
        request = q, 1
    send = network.transmit
    code = send(level, j, h, request)
    x = 2*rng.getrandbits(1)-1
    w = sign_channel.draw(ticket(v, code), rng)
    q = code[0]
    i, a = send(level, h, j, (q, x))
    k, b = send(level, h, j, (q, x*w))
    confirm, c = send(level, j, h, (q, janus.compare(a, b)))
    if code != request or (i, k, confirm) != (q, q, q) or (a, b, c) != (x, x*w, w):
        raise ValueError("Broken echo")
    return balance.Reply(j, code, janus.Page(a, q, b, c))


def relay(level, j, h, word):
    return tuple(balance.relay(level, j, h, r) for r in word)


def settle(level, seed, order=0):
    """Each end has its own outgoing and incoming log for each neighbour."""
    logs = {}

    def write(h, r, old, heard, neighbours):
        word = []
        for slot, j in enumerate(neighbours):
            if old is None:
                logs[h, j] = ([], [])
            else:
                other, = (row for row in heard[j] if row.peer == h)
                logs[h, j][(r-1) % 2].append(old[slot])
                logs[h, j][r % 2].append(other)
            word.append(exchange(level, seed, h, j, logs[h, j][r % 2]))
        return tuple(word)

    return settle_pages(level, order, write, relay)
