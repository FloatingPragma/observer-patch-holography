"""Read the four-child comparison from the children's own words and receipts."""

from functools import lru_cache

from ..janus_carry.law import field
from ..janus_carry.reader import reduce_row
from ..janus_carry.trial import neighbours
from .reader import predict


def product(word):
    return int(field(word) < 0)


def read(children, side):
    """Three corners in the local chart then the centre. Launch has index 1."""
    if len(children) != 4 or side not in (0, 2):
        raise ValueError("Expected one patch and an outward slot")
    corners = children[:3]
    centre = product(children[3][1].reply)
    second = sum(product(book[3].reply) for book in corners) % 2

    def incoming(position):
        return (
            sum(product(book[1 + position].received[side][1]) for book in corners) % 2
        )

    a, b = incoming(1), incoming(5)
    return centre, a, centre ^ a ^ second, centre ^ a ^ b, a ^ second ^ b


def copy(mask):
    return sum(15 << (4 * i) for i in range(20) if mask >> i & 1)


class MixedOpening(ValueError):
    """The delivered products contradict the copy assumption."""


def opening(book):
    """Read the copied opening from one child's first deliveries."""
    seen = {}
    origins = set()
    for entry in book:
        for i, word in entry.new:
            origins.add(i)
            value = product(word)
            if seen.setdefault(i // 4, value) != value:
                raise MixedOpening("Opening disagrees within a patch")
    if origins != set(range(80)):
        raise ValueError("Incomplete opening")
    return sum(bit << i for i, bit in seen.items())


@lru_cache(maxsize=4)
def design(u, level):
    """Coefficients of the unknown 20 launch bits from the declared rule."""
    near = neighbours(level)
    cols = []
    for j in range(20):
        x = copy(1 << j) if level else 1 << j
        cols.append((x,) + predict(near, copy(u) if level else u, x, 9 if level else 4))
    return tuple(
        tuple(
            sum(((v >> h) & 1) << i for i, v in enumerate(column))
            for h in range(len(near))
        )
        for column in zip(*cols, strict=True)
    )


def add(basis, key, value):
    k, v = reduce_row(basis, key, value)
    if k:
        basis[k.bit_length() - 1] = k, v
    elif v:
        raise ValueError("Inconsistent preparation or report")


def recover(home, children):
    """Four children, through local position ten. No launch data from outside the books."""
    if len(children) != 4 or any(len(book) < 12 for book in children):
        raise ValueError("Incomplete patch")
    if len({product(book[1].reply) for book in children}) != 1:
        raise ValueError("Different local launches")
    u = opening(children[3][:12])
    fine = design(u, 1)
    basis = {}
    add(basis, 1 << home, product(children[3][1].reply))
    for book in children:
        for t, entry in enumerate(book[2:12]):
            for peer, word in entry.received:
                if peer // 4 != home:
                    add(basis, fine[t][peer], product(word))
    readings = []
    for row in design(u, 0):
        k, v = reduce_row(basis, row[home], 0)
        if k:
            raise ValueError("Underdetermined parent")
        readings.append(v)
    return tuple(readings)
