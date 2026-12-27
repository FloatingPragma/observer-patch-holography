"""An opening forecast, a reverse reconstruction and a blind product score."""

from collections import Counter
from functools import cache, reduce
from hashlib import sha256
import json
from operator import xor
from random import Random

from ...janus import network
from ...janus_exchange.audit import check, digest
from .. import audit
from . import route_trial, routed

WINDOWS = (2, 4, 6, 8)
LIMIT = 36_000


def incoming(near, rows):
    return [reduce(xor, (rows[j, h] for j in ring)) for h, ring in enumerate(near)]


def step(near, old, current):
    totals = incoming(near, current)
    return {(h, j): old[h, j] ^ totals[h] ^ current[j, h] for h, j in current}


@cache
def forecast(level):
    """Bit masks on the 3N opening signs. No later message is an input."""
    near, distances, end = audit.shells(level)
    first = {(h, j): (7 ^ (1 << slot)) << (3*h)
             for h, ring in enumerate(near) for slot, j in enumerate(ring)}
    rows = [dict.fromkeys(first, 0), first]
    for _ in range(end):
        rows.append(step(near, rows[-2], rows[-1]))
    rows = rows[1:]
    if level:
        for t in WINDOWS:
            for (h, _), v in rows[t].items():
                check(max(distances[h][j] for j in range(len(near))
                          if v & (7 << (3*j))) == t)
    target = 8 if level else 3
    mask = incoming(near, rows[target])[0]
    missing = min(j for j in range(len(near))
                  if distances[0][j] == target+1 and mask & (7 << (3*j)))
    return rows, target, mask, missing


def opening(books):
    reports = dict(item for entry in books[0] for item in entry.new)
    check(len(reports) == len(books))
    return sum(int(p.reply.page.x < 0) << (3*h+i)
               for h, word in reports.items() for i, p in enumerate(word))


def measurements(books, near, t):
    """Read the three pair signs from the direct copies at the next homes."""
    result = {}
    for h, ring in enumerate(near):
        for j in ring:
            word = dict(books[j][t+1].received)[h]
            check(word == books[h][t].reply)
            a, b = [p.reply.page.x for p in word if p.reply.peer != j]
            result[h, j] = int(a != b)
    return result


def scalar(near, start, target):
    """Separate neighbour recurrence, with no routing of directed comparisons."""
    old, now = [0]*len(near), incoming(near, start)
    for _ in range(target):
        old, now = now, [old[h] ^ reduce(xor, (now[j] for j in ring))
                         for h, ring in enumerate(near)]
    return now[0]


def sign(bits, mask):
    return 1-2*((bits & mask).bit_count() % 2)


def check_cuts(near, earlier, current):
    """Check all singleton cuts and the cycle space on the delivered signs."""
    field = incoming(near, current)
    for h, row in enumerate(near):
        check(field[h] == reduce(xor, (current[h, j] ^ current[j, h] for j in row)))
    # The ratio to the expected loop pattern must be a vertex gradient.
    potential = {0: 0}
    stack = [0]
    while stack:
        h = stack.pop()
        for j in near[h]:
            edge = current[h, j] ^ current[j, h] ^ earlier[h, j] ^ earlier[j, h]
            expected = potential[h] ^ edge
            if j not in potential:
                stack.append(j)
                potential[j] = expected
            check(potential[j] == expected)
    check(len(potential) == len(near))


def verify(level, seed, books, bits):
    near, _, end = audit.shells(level)
    rows, _, _, _ = forecast(level)
    flips = {}
    for t in range(1, end+1):
        for h, ring in enumerate(near):
            source = Random(f"Janus comparisons/{level}/{seed}/{h}/{t}")
            factor = 1 if source.getrandbits(1) else -1
            flips[h, t] = [factor*sign(bits, rows[t][h, j]) for j in ring]
    route_trial.inspect(level, seed, books, pulses=flips)
    start = measurements(books, near, 0)
    trivial = dict.fromkeys(start, 0)
    future = start
    for t in range(1, end+1):
        current, future = future, measurements(books, near, t)
        check_cuts(near, trivial if t % 3 == 2 else start, future)
    for _ in range(end-1):
        future, current = current, step(near, future, current)
    check(current == start)


def product_pairs(level, books, bits):
    """The pair is fixed before scoring. Only the four products enter Y."""
    near, _, _ = audit.shells(level)
    rows = forecast(level)[0]
    for t in WINDOWS:
        for h, ring in enumerate(near):
            active = [p.reply.peer for p in books[h][t].reply if p.reply.request[1] < 0]
            if len(active) < 2:
                continue
            left, right = active[:2]
            other, = (j for j in ring if j not in (left, right))
            b = sign(bits, rows[t][h, other])
            y = 1
            for j in (left, right):
                k = near[j][near[j].index(h)-1]  # even t, positive sense
                y *= route_trial.emission(books, (h, j), t).page.w
                y *= route_trial.emission(books, (j, k), t+1).page.w
            yield b, y


def collect(level, paired):
    first, size = ((23700000, 32), (23710000, 192))[level]
    if not paired:
        first += 20000
    sha = sha256()
    near, _, _ = audit.shells(level)
    _, t, mask, missing = forecast(level)
    scores = Counter()
    used = errors = guessed = 0
    for seed in range(first, first+size):
        books = routed.settle(level, seed, seed % 3, paired=paired)
        if seed == first:
            for order in range(3):
                check(books == routed.settle(level, seed, order, paired=paired))
        bits = opening(books)
        if paired:
            verify(level, seed, books, bits)
        else:
            route_trial.inspect(level, seed, books)
        sha.update(bytes.fromhex(digest(books)))
        actual = incoming(near, measurements(books, near, t))[0]
        predicted = scalar(near, measurements(books, near, 0), t)
        check(1-2*predicted == sign(bits, mask))
        errors += actual != predicted
        guessed += 1-2*actual != sign(bits & ~(7 << (3*missing)), mask)
        if level and used < LIMIT:
            for b, y in product_pairs(level, books, bits):
                scores[b, y] += 1
                used += 1
                if used == LIMIT:
                    break
    check(used == (LIMIT if level else 0))
    return dict(first=first, size=size, homes=len(near), paired=paired,
                atlas=network.levels()[level][1].mesh[0]["native_sha256"],
                sha256=sha.hexdigest(), target=t, withheld=missing,
                errors=errors, restricted_errors=guessed,
                pairs=[[scores[b, y] for y in (-1, 1)] for b in (-1, 1)])


if __name__ == "__main__":
    print(json.dumps([collect(level, paired) for level in (0, 1)
                      for paired in (True, False)], indent=2))
