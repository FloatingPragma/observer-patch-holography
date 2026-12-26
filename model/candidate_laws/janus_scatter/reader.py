"""Two readers. Only the return audit sees encoded signs after the opening."""

from math import log1p, prod

from ..janus_turn import reader as turn

BIAS = 32/729
RULES = ("free", "fixed", "scatter")


def y(page):
    return 1 if page & 2 else -1


def labels(word):
    if not word[0]:
        return tuple(map(y, word[1:]))
    a, b = tuple(map(y, word[1::2])), tuple(map(y, word[2::2]))
    local = [b[i]*a[(i+1) % 3]*a[(i+2) % 3] for i in range(3)]
    return tuple(local[(k+word[0]) % 3] for k in range(3))


def permute(triple, fixed=False, inverse=False):
    x, y, z = triple
    if (fixed or x+y+z > 0) != inverse:
        return z, x, y
    return y, z, x


def wiring(near):
    return [[(j, near[j].index(h)) for j in row] for h, row in enumerate(near)]


def cross(words, edges):
    return [tuple(words[j][k] for j, k in row) for row in edges]


def forecast(opening, edges, r, fixed):
    """What will be the product entering each home one entry before r?"""
    words = opening
    for _ in range(r-2):
        words = [permute(row, fixed) for row in cross(words, edges)]
    return [prod(row) for row in cross(words, edges)]


def final_scores(data):
    near, books = data["near"], data["books"]
    r = len(books[0])-2
    opening = [labels(book[0][0]) for book in books]
    edges = wiring(near)
    fixed, scatter = (forecast(opening, edges, r, x) for x in (True, False))
    for h in turn.panel(near):
        signals = tuple(turn.inputs(near, h, books[h][r][1]))
        fresh = tuple(turn.first_pages(near, books, h, r))
        x = turn.evidence(signals, fresh)
        yield [log1p((turn.MAJORITY-BIAS*u)*x) for u in (0, fixed[h], scatter[h])]


def recover(last, edges, steps, fixed):
    """Use only the last new words and the contact chart."""
    words = [labels(word) for word in last]
    for _ in range(steps):
        words = cross([permute(row, fixed, True) for row in words], edges)
    return words


def check_votes(h, book, near, count, routed=False):
    """Reconstruct routes from this author's inputs, verdicts and tie signs."""
    first = book[1][1]
    incoming = tuple(turn.inputs(near, h, first))
    delta = (0 if routed else turn.orientation(*incoming)) or prod(
        y(word[1+near[j].index(h)]) for j, word in zip(near[h], first, strict=True))
    for word, heard, _ in book[1:count+1]:
        if word[0] != delta:
            raise ValueError("Wrong route for the preceding votes")
        tally = 0
        for i, p in enumerate(turn.inputs(near, h, heard)):
            a, b = word[1+2*i:3+2*i]
            tally += y(b) if routed else (turn.orientation(turn.signed(b), turn.signed(a), p) or y(b))
        delta = 1 if tally > 0 else -1


def audit(data, rule):
    """Check all contacts from receipts and the inverse separately."""
    near, books = data["near"], data["books"]
    edges, fixed = wiring(near), rule == "fixed"
    count = len(books[0])-2
    for h, book in enumerate(books):
        check_votes(h, book, near, count, rule == "routed")
    last = [book[count][0] for book in books]
    opening = [labels(book[0][0]) for book in books]
    restored = recover(last, edges, count, fixed)
    distance = sum(x != y for a, b in zip(restored, opening, strict=True)
                   for x, y in zip(a, b, strict=True))
    if rule != "free" and distance:
        raise ValueError("Inverse did not recover the openings")

    for r in range(1, count+2):
        incoming = []
        for book, row in zip(books, edges, strict=True):
            read = tuple(labels(word)[k] for word, (_, k) in zip(book[r][1], row, strict=True))
            if r <= count and rule != "free" and permute(read, fixed) != labels(book[r][0]):
                raise ValueError("Scatter changed a contact")
            incoming.append(read)
        yield r, opening, incoming, distance
