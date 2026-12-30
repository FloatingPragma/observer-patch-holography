"""Four-observer work geometry, computed from signed debit counts."""

from fractions import Fraction as Q
from itertools import combinations

BUYERS = (160, 167, 164, 162)
SOURCES = (1603, 189)
REGION = {1603, 164, 189}
DOSES = (24, 48, 96, 192)
PAIRS = tuple(combinations(BUYERS, 2))
FACES = tuple(combinations(BUYERS, 3))


def charges(books, chart):
    pages = {int(h): bytes.fromhex(b) for h, b in books.items()}
    lanes = {}
    for h, tape in pages.items():
        for port, peer in enumerate(chart[str(h)][0]):
            lane = bytes(w // 8 for w in tape if w % 8 == port)
            lanes[h, peer] = len(lane)
            if peer in pages:
                incoming = 3 + chart[str(peer)][1].index(h)
                assert lane == bytes(w // 8 for w in pages[peer] if w % 8 == incoming)
    return lanes


def ranges(matrix, n):
    return {
        (a, b): Q(matrix[a][a] + matrix[b][b] - matrix[a][b] - matrix[b][a], 3 * n)
        for a, b in PAIRS
    }


def measure(table):
    d = {(u, v): q for (a, b), q in table.items() for u, v in ((a, b), (b, a))}
    d.update({(a, a): 0 for a in BUYERS})

    def gram(points):
        a, *others = points
        return [[(d[a, b] + d[a, c] - d[b, c]) / 2 for b in others] for c in others]

    def det(x):
        if not x:
            return 1
        return sum(
            (-1) ** i * r * det([row[:i] + row[i + 1 :] for row in x[1:]])
            for i, r in enumerate(x[0])
        )

    face2 = [det(gram(p)) / 4 for p in FACES]
    volume2 = det(gram(BUYERS)) / 36
    assert min(face2) > 0 and volume2 > 0
    return face2, volume2


def columns(panel, n, mask, method):
    matrix = {}
    for h in BUYERS:
        key = f"{n}/{h}"
        curr = charges(panel[str(mask)][key], panel["chart"])
        if method == "source-last":
            blank = charges(panel["vacant"][key], panel["chart"])
            curr = {k: v + blank[k] for k, v in curr.items()}
        matrix[h] = {
            u: sum(curr[u, v] for v in panel["chart"][str(u)][0]) for u in BUYERS
        }
    return matrix
