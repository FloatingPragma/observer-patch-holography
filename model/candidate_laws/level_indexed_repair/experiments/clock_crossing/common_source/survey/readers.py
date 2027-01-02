"""Directly compare the two native columns and test geometric controls."""

from fractions import Fraction
from itertools import product


CENTRE = 6
X = (6, 12, 4, 22)
Y = (3, 9, 21, 17)
PREDICTION = ((1, 1, 1, 3), (1, 3, 3, 5), (3, 1, 3, 1), (3, 3, 1, 5))


def local(word):
    # Debit and receipt tallies only. Index zero is the purchase cut.
    spent = [0]
    groups = [0]
    n = 0
    for byte in word:
        if byte % 8 < 3:
            n += 1
        else:
            groups.append(groups[-1]+int(len(spent) == 1 or n > spent[-1]))
            spent.append(n)
    return spent, groups


def trip(word, mark, here, there, before, other):
    """Use absolute registered marks. Return local credit positions and clock readings."""
    issues, groups = local(word)
    assert len(issues)-1 == len(here)
    remote = next(i for i, x in enumerate(there, 1) if x >= before+mark)
    reply = next(i for i, x in enumerate(here, 1) if x >= other+remote)
    return remote, reply, issues[reply]-issues[mark], groups[reply]-groups[mark]


def pairs(words, readers, index, degrees):
    observations = {}
    for entry in readers:
        report = entry["reports"][index]
        for k, u in enumerate(entry["pair"]):
            v = entry["pair"][1-k]
            for j in (1, 2, 3):
                here, there = report["columns"][k], report["columns"][1-k]
                a, b = report["cuts"][k], report["cuts"][1-k]
                key = u, v, j
                assert key not in observations
                observations[key] = trip(words[u], j*degrees[u], here, there, a, b)
    return observations


def matrix(words, readers):
    """All eight registered stations have three working contacts."""
    measured = pairs(words, readers, 0, dict.fromkeys(X+Y, 3))
    assert len(measured) == 96
    for i, u in enumerate(X):
        for j, v in enumerate(Y):
            d = PREDICTION[i][j]
            for a, b in ((u, v), (v, u)):
                for k in (1, 2, 3):
                    assert measured[a, b, k][2:] == (3*d, d)
    return measured


def connected(edges, vertices):
    start = vertices[0]
    seen = {start}
    for _ in vertices:
        seen.update(b for a, b in edges if a in seen)
        seen.update(a for a, b in edges if b in seen)
    return seen == set(vertices)


def controls():
    line = {12: -2, 3: -1, 6: 0, 9: 1, 4: 2, 17: 3, 21: 0}
    rays = {6: (0, 0), 3: (1, 0), 12: (2, 0), 9: (0, 1), 4: (0, 2),
            17: (0, 3), 21: (-1, -1), 22: (-2, -2)}
    edges = {(u, v): PREDICTION[i][j] for i, u in enumerate(X) for j, v in enumerate(Y)}
    for rows in (X[:3], X):
        for near in (True, False):
            links = [(u, v) for u, v in product(rows, Y) if (edges[u, v] == 1) == near]
            assert connected(links, rows+Y)
    for (u, v), d in edges.items():
        if u in line:
            assert abs(line[u]-line[v])+int(v == 21) == d
        # The basis vectors meet at 120 degrees. Check rounding upward
        # by squared lengths, including the 22 comparisons omitted above.
        x, y = (a-b for a, b in zip(rays[u], rays[v], strict=True))
        square = Fraction(49, 50)**2*(x*x+y*y-x*y)
        assert (d-1)**2 < square < d*d
    for anchor, inner in ((12, 3), (4, 9), (22, 21)):
        for end in (3, 9, 21):
            if end != inner:
                assert edges[anchor, end] == 3
                assert edges[anchor, inner] == edges[6, inner] == edges[6, end] == 1
