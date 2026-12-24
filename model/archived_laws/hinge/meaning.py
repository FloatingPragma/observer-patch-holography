"""A2 on signed contacts. A marked patch and a face have distinct refinements."""

from itertools import product

from . import memory
from .screen import FACES
from .signed_service import LINKS, PATCH


def rotations():
    """All oriented automorphisms, determined by a directed edge."""
    third = {}
    for face in FACES:
        for i in range(3):
            a, b, c = face[i:] + face[:i]
            third[a, b] = c
    lookup = {frozenset(face): i for i, face in enumerate(FACES)}
    for edge in third:
        move = dict(zip(FACES[0][:2], edge))
        while len(move) < 12:
            old = len(move)
            for (a, b), c in third.items():
                if a in move and b in move:
                    other = third[move[a], move[b]]
                    assert move.setdefault(c, other) == other
            assert len(move) > old
        assert len(set(move.values())) == 12
        yield tuple(lookup[frozenset(move[v] for v in face)] for face in FACES)


def marked_patch(screen):
    """Four sectors of corner zero and the radial neighbour of the first."""
    step = 4**screen.level
    cells = [i * step for i in (0, 1, 2, 3)]
    (radial,) = set(map(int, screen.across[cells[0]])) - set(cells)
    return tuple(cells + [radial])


def chart(screen, cells):
    """Find the unique cyclic slot correspondence at each marked home."""
    if len(cells) != 5 or len(set(cells)) != 5:
        raise ValueError("Five distinct cells are required")
    images = dict(zip(PATCH, cells))
    chart = []
    for h in PATCH:
        offsets = set()
        for edge, word in LINKS.items():
            if h in edge:
                (other,) = edge - {h}
                slots = list(screen.across[images[h]])
                if images[other] not in slots:
                    raise ValueError("Missing facing contact")
                k = slots.index(images[other])
                offsets.add((k - "XYZ".index(word[PATCH.index(h)])) % 3)
        if len(offsets) != 1:
            raise ValueError("The same cyclic convention must transport every contact")
        (r,) = offsets
        chart.append(str.maketrans("IXYZ", "I" + "XYZ"[r:] + "XYZ"[:r]))
    return chart


def transport(shifts, word):
    return "".join(x.translate(t) for x, t in zip(word, shifts, strict=True))


def move_counts(shifts, counts):
    return {transport(shifts, q): v for q, v in counts.items()}


def check_products(shifts):
    """All axes and four physical questions on all 4^5 comparison coordinates."""
    words = ["".join(row) for row in product("IXYZ", repeat=5)]
    image = {word: transport(shifts, word) for word in words}
    assert len(set(image.values())) == len(words)
    commands = [q for q in words if q.count("I") == 4] + list(LINKS.values())
    for a in commands:
        for q in words:
            b, r = image[a], image[q]
            assert memory.compatible(a, q) == memory.compatible(b, r)
            if memory.compatible(a, q):
                aq, sign = memory.product(a, q)
                if (image[aq], sign) != memory.product(b, r):
                    raise ValueError("An oriented product has changed sign")
    return len(words) * len(commands)
