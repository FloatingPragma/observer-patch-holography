"""A fixed source. Every setting uses the same directed preparation payments."""

from itertools import product

AXES = ("Z", "L", "R", "D")
CHOICES = tuple(product(range(2), repeat=2))
TICKETS = tuple(product(range(2), repeat=3))


def template():
    """name: (first payee, mask, initial stock). Two independent cells."""
    sites = {"u": ("v", 3, 0), "v": ("u", 5, 0), "g": ("v", 5, 1)}
    for i in ("0", "1"):
        sites["r" + i] = ("g", 5, 1)
        sites["k" + i] = ("r" + i, 7, 1)
    for i, target in (("u", "u"), ("0", "r0"), ("1", "r1")):
        sites["e" + i] = (target, 3 if i == "u" else 5, 1)
        sites["c" + i] = ("e" + i, 7, 1)
    return sites


def programs():
    # Z or L before the switch, either pole, eight equal census tickets.
    for axis, sign, ticket in product(("Z", "L"), range(2), TICKETS):
        for flip in (0, 1):
            name = axis + str(sign) + "-" + "".join(map(str, ticket)) + "-" + str(flip)
            yield name, axis, sign, ticket, flip


def source(axis, sign, ticket):
    """Split at least one pair and lock a single comparison."""
    a, coin, side = ticket
    if axis == "Z":
        # Split a chosen pair. Independently decide whether to split the other.
        da, db = (1, 1) if coin else (side, 1 - side)
        b = a ^ sign
    else:
        # Try splitting A. If unsplit, B must split. Otherwise use the spare bit.
        da, db = coin, side if coin else 1
        b = a ^ sign ^ db
    # Each gate has a local and an exchanged split instruction.
    return (a, a ^ da, a ^ db), (b, b ^ db, b ^ da)


def schedule(config, flip):
    """Per pair. Each list is a sequence of payers, one payment apiece."""
    write = []
    for i, bit in zip(("u", "0", "1"), config, strict=True):
        e, c = "e" + i, "c" + i
        write.extend([c, e] if bit else [e, c])
    switch = ["r" + str(flip), "g", "k0", "k1", "r" + str(1 - flip)]
    return write, switch


SUPPLY = ("eu", "cu", "e0", "c0", "e1", "c1", "k0", "k1")
RETIRE = ("eu", "e0", "e1", "r0", "r1", "g", "eu", "g")
