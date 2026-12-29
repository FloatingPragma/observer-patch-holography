"""Two loop readings predicted from eight Janus v1 collections at local v6.

The field sums the two signs in their requested directions. The detector
uses the projected commands a,b and reads (a.a - b.b, 2 a.b). Interpolate
commands before applying this quadratic. A winding counts a net index.
It does not count individual zeros or establish particle identity.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json

from .. import law, network
from .readings import NEAR, OPP

SEED = 1044
LOOPS = ((0, 1, 3, 4, 2), (0, 2, 8, 9, 5))
PATCH = sorted(set().union(*LOOPS))


def commands(pages):
    a, b = [0] * 12, [0] * 12
    for x, q, y, w in pages:
        assert x * y == w
        a[q] += x
        b[q] += y
    return tuple(a), tuple(b)


def sign(value):
    """Exact sign of r + s sqrt(5) for integer coefficients."""
    r, s = value
    t = r if r * r > 5 * s * s else s
    return (t > 0) - (t < 0)


@lru_cache(maxsize=4096)
def project(v):
    """Apply sqrt(5) times the Gram matrix of the twelve unit directions."""
    d = [v[i] - v[j] for i, j in enumerate(OPP)]
    return tuple((sum(d[j] for j in row if j != i), d[i]) for i, row in enumerate(NEAR))


@lru_cache(maxsize=8192)
def polar(p, q):
    """Symmetric bilinear form. On the diagonal this is the scaled detector."""
    a, b = p
    x, y = map(project, q)
    terms = list(zip(a, b, x, y, strict=True))
    return (
        tuple(sum(u * e[k] - v * f[k] for u, v, e, f in terms) for k in (0, 1)),
        tuple(sum(u * f[k] + v * e[k] for u, v, e, f in terms) for k in (0, 1)),
    )


def separated(nodes):
    # All quadratic images of convex mixtures are convex combinations
    # of these polar values. A strict common sign keeps the hull off zero.
    values = [polar(p, q) for p, q in combinations_with_replacement(nodes, 2)]
    return any(all(sign(z[k]) == s for z in values) for s in (-1, 1) for k in (0, 1))


def plus(p, q):
    return tuple(tuple(a + b for a, b in zip(x, y)) for x, y in zip(p, q))


def crossing(p, q, depth=18):
    """Signed crossing of the positive ray, with a half-open endpoint rule."""
    if separated((p, q)):
        # Within one open half-plane, replacing the arc by its chord
        # preserves the degree. A vertical sign change fixes the x sign.
        x, y = polar(p, p)
        above = int(sign(polar(q, q)[1]) > 0) - int(sign(y) > 0)
        return above if sign(x) > 0 else 0
    if not depth:
        raise ValueError("Unresolved arc at the detector origin")
    # Double the endpoints to clear the midpoint denominator.
    m = plus(p, q)
    return crossing(plus(p, p), m, depth - 1) + crossing(m, plus(q, q), depth - 1)


def edges(loop):
    return zip(loop, loop[1:] + loop[:1])


def indices(row):
    return [sum(crossing(row[i], row[j]) for i, j in edges(f)) for f in LOOPS]


def clear_hull(nodes, corners=None, depth=22):
    """Certify every convex interpolation on a contact between v6 and v7."""
    if separated(nodes):
        return True
    if not depth:
        return False
    if corners is None:
        corners = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))

    def length(edge):
        i, j = edge
        return sum((a - b) ** 2 for a, b in zip(corners[i], corners[j]))

    # Bisect a longest edge of the simplex of mixture coefficients.
    i, j = max(combinations_with_replacement(range(4), 2), key=length)
    for k in (i, j):
        sub = [plus(p, p) for p in nodes]
        sub[k] = plus(nodes[i], nodes[j])
        coords = [tuple(2 * x for x in v) for v in corners]
        coords[k] = tuple(a + b for a, b in zip(corners[i], corners[j]))
        if not clear_hull(sub, coords, depth - 1):
            return False
    return True


def pool(books):
    """Match receipts using only the eight receivers' v6 collections."""
    seals = {}
    for h in PATCH:
        for i, seal in books[h].items():
            assert seals.setdefault(i, seal) == seal

    # Two different first pages are absent from the complete seals.
    # With just two missing authors these pages name them unambiguously.
    own = {i: pages for i, (pages, _) in seals.items()}
    seen = {pages[0] for pages in own.values()}
    graph = {}
    for h, (pages, heard) in seals.items():
        graph[h] = []
        for k, prefix in enumerate(heard, 1):
            t = len(prefix)
            if prefix[0] in seen:
                (peer,) = [
                    j
                    for j, (other, box) in seals.items()
                    if j != h and other[:t] == prefix and box[t - 1] == pages[:k]
                ]
            else:
                peer = prefix[0]
                old = own.get(peer, ())
                assert old[:t] == prefix[: len(old)]
                own[peer] = max(old, prefix, key=len)
            graph[h].append(peer)
        assert len(set(graph[h])) == 3
    assert len(seals) == 18 and len(own) == 20
    for loop in LOOPS:
        for i, j in edges(loop):
            k = loop[(loop.index(j) + 1) % len(loop)]
            assert graph[j][(graph[j].index(i) + 1) % 3] == k
    return own, graph


def forecast(books):
    """Enumerate the finite legal next readings without later books or the seed."""
    own, graph = pool(books)
    (missing,) = [i for i, pages in own.items() if len(pages) < 3]
    known = sum(map(len, own.values()))
    assert known == 59
    # Each next ball adds the neighbours of the authors already present.
    authors = {
        h: set(book).union(*(graph[i] for i in book)) for h, book in books.items()
    }
    previous = own[missing][-1]
    p = network.pole(previous.q, previous.w)
    alternatives = Counter()
    for q, u in product(network.ports, repeat=2):
        x, y = law.reports(p, q, u)
        alternatives[law.Page(x, q, y, law.compare(x, y))] += 1

    outcomes = set()
    for last in alternatives:
        full = {**own, missing: (*own[missing], last)}
        row = {h: commands(page for j in authors[h] for page in full[j]) for h in PATCH}
        outcomes.add(tuple(indices(row)))
    (answer,) = outcomes
    return dict(
        known_pages=known,
        missing_author_prefix=own[missing],
        question_pole_count=sum(alternatives.values()),
        possible_pages=sorted(alternatives.items()),
        predicted_v7=answer,
    )


def measure(start, order):
    issued, logs, _, clocks = law.run(0, start, order=order)
    assert all(v == list(range(1, 10)) for v in clocks)
    books = {h: logs[h][2] for h in PATCH}
    prediction = forecast(books)
    rows = {
        v: {
            h: commands(page for own, _ in logs[h][v - 4].values() for page in own)
            for h in PATCH
        }
        for v in (6, 7, 8)
    }
    measured = {v: indices(row) for v, row in rows.items()}
    assert tuple(measured[7]) == prediction["predicted_v7"]
    assert logs[19][-1][19][0][:2] == prediction["missing_author_prefix"]
    assert logs[19][-1][19][0][-1] in dict(prediction["possible_pages"])
    contacts = sorted({tuple(sorted(edge)) for f in LOOPS for edge in edges(f)})
    clear = [
        [i, j]
        for i, j in contacts
        if clear_hull((rows[6][i], rows[6][j], rows[7][i], rows[7][j]))
    ]
    final = logs[19][-1]
    for log in logs:
        assert log[-1] == final
        for book in log:
            assert all(final[i] == seal for i, seal in book.items())
    return dict(
        digest=network.digest(issued, logs),
        forecast=prediction,
        measured=measured,
        certified_contacts_v6_v7=clear,
        seals=[final[i] for i in range(20)],
        patch_collections={h: [sorted(logs[h][r]) for r in (2, 3, 4)] for h in PATCH},
    )


def certificate(order=0):
    start = law.opening(20, SEED)
    original = measure(start, order)
    changed = list(start)
    p, slots = changed[2]
    q, u = slots[2]
    changed[2] = p, (*slots[:2], (q, network.opp[u]))
    control = measure(tuple(changed), order)
    return dict(
        law="Janus v1",
        seed=SEED,
        homes=20,
        loops=LOOPS,
        observers=PATCH,
        versions=[6, 7, 8],
        modular_step="pi / (6 log 3)",
        page="x,q,y,w",
        original=original,
        opposite_pole_author_2_slot_3=control,
    )


if __name__ == "__main__":
    result = certificate()
    (law.RECORDS / "pair.json").write_text(
        json.dumps(result, separators=(",", ":")) + "\n"
    )
    for key in ("original", "opposite_pole_author_2_slot_3"):
        run = result[key]
        print(key, run["measured"], len(run["certified_contacts_v6_v7"]))
