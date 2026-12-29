"""Coarse projections on ordinary fine records, without a common copied launch."""

from functools import lru_cache

from ..janus_carry.reader import reduce_row
from ..janus_carry.trial import neighbours
from .patch import product, design, add

MASKS = (8, 7, 15)


def project(x, mask):
    return sum(((((x >> (4 * i)) & mask).bit_count()) & 1) << i for i in range(20))


def lift(row, mask):
    return sum(mask << (4 * i) for i in range(20) if row >> i & 1)


@lru_cache(maxsize=1)
def columns(u):
    """Eighty independent launch coordinates, one bit per coefficient."""
    near = neighbours(1)
    x = y = [1 << i for i in range(80)]
    memory = [0] * 80
    result = [y]
    for _ in range(10):
        z = x.copy()
        for i, adj in enumerate(near):
            for j in adj:
                v = memory if (u >> i ^ u >> j) & 1 else y
                z[i] ^= v[i] ^ v[j]
        memory = [a ^ b for a, b in zip(memory, y, strict=True)]
        x, y = y, z
        result.append(y)
    return result


def estimate(home, books):
    """The caller supplies only the named readers in this comparison."""
    seen = {i: product(word) for entry in books[4 * home] for i, word in entry.new}
    if set(seen) != set(range(80)):
        raise ValueError("Incomplete coverage")
    u = sum(v << i for i, v in seen.items())
    rows = columns(u)
    basis = {}

    # The internal products follow from launches and the external receipts.
    for i, book in books.items():
        add(basis, 1 << i, product(book[1].reply))
        for t, entry in enumerate(book[2:]):
            for peer, word in entry.received:
                if peer not in books:
                    add(basis, rows[t][peer], product(word))

    answers = {}
    for mask in MASKS:
        reply = []
        for row in design(project(u, mask), 0):
            k, v = reduce_row(basis, lift(row[home], mask), 0)
            if k:
                break
            reply.append(v)
        if len(reply) == 5:
            answers[mask] = tuple(reply)
    return answers, len(basis)


def neighbourhoods(home, books):
    members = set(range(4 * home, 4 * home + 4))
    for _ in range(3):
        yield {i: books[i] for i in members}
        members.update({j for i in members for j, _ in books[i][1].received})
