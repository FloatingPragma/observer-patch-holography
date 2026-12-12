"""Compile the two conditional circulations as nearest-neighbour full swaps."""

from collections import Counter
from itertools import pairwise

from ... import native

P = native.p
HALO = {(0, 0): 1, **{tuple(q): 1 for q in P.U}}
FLOWER = P.add((1, HALO), (1, P.UNIT))
DOUBLE = {(0, 0): 2}
SOURCES = {"both": FLOWER, "double": DOUBLE}


def cycle(stream, root, reverse=False):
    nxt = {}
    for (a, b), q in P.boundary(stream).items():
        if q:
            assert abs(q) == 1
            if (q < 0) != reverse:
                a, b = b, a
            assert a not in nxt
            nxt[a] = b
    order = [root]
    while nxt[order[-1]] != root:
        v = nxt[order[-1]]
        assert v not in order
        order.append(v)
    assert set(order) == set(nxt)
    arc = list(pairwise(order + [order[0]]))
    return order, [arc[-1]] + arc[:-1] + arc[-3::-1]


def run(choice, shape, parity=0):
    """Use the same booking on both orders and all three colours."""

    def opening(x, colour):
        return native.opening((x[0] + 3 * parity, x[1]), colour)

    left = P.ring(P.ORIGIN)[2 * choice]
    inner, one = cycle(P.UNIT, left)
    (right,) = [z for z in P.neighbours(left) if z not in inner]
    outer, two = cycle(HALO, right, True)
    assert set(inner).isdisjoint(outer)
    word = one + two if shape == "both" else one * 2 + [(left, right)] * 24
    region = set(inner + outer)
    prep = []
    targets = [(x, 5) for x in inner + outer if x != left]
    if choice:
        targets.append((left, 1))
    # Deterministic blue and lower reservoirs on the opposite sublattice.
    used = set()
    for pos, q in targets:
        if opening(pos, 2) == q:
            continue
        src = min(
            (
                (3 * i - 1, 3 * j - 1)
                for i in range(-6, 7)
                for j in range(-6, 7)
                if (3 * i - 1, 3 * j - 1) not in region | used
                and opening((3 * i - 1, 3 * j - 1), 2) == q
            ),
            key=lambda x: sum((u - v) ** 2 for u, v in zip(pos, x, strict=True))
            + (sum(pos) - sum(x)) ** 2,
        )
        used.add(src)
        prep.extend(native.route(pos, src))
    for colour in (1, 2, 3):
        results = []
        for parked in (False, True):
            bridge = [(left, right)] if parked else []
            flux = Counter()
            data = {}

            def play(sequence):
                for a, b in sequence:
                    assert b in P.neighbours(a)
                    z = P.swap_term(
                        data.get(a, opening(a, colour)),
                        data.get(b, opening(b, colour)),
                    )
                    data[a], data[b] = z.left, z.right
                    flux[P.edge(a, b)] += z.flux * (1 if a < b else -1)

            play(prep)
            assert data.get(left, opening(left, colour)) == (1 if choice else colour)
            assert all(data.get(x, opening(x, colour)) == q for x, q in targets)
            play(bridge + word + bridge + prep[::-1])
            assert all(stock == opening(x, colour) for x, stock in data.items())
            results.append(flux)
        expected = HALO if shape == "both" else {}
        for got, label, q in zip(
            results,
            [P.UNIT if shape == "both" else DOUBLE, expected],
            [4, -4],
            strict=True,
        ):
            assert got == Counter(P.boundary(P.add((q, label))))
        assert P.add((1, results[0]), (-1, results[1])) == P.add(
            (4, P.boundary(SOURCES[shape]))
        )
    return dict(
        choice=choice,
        preparation=len(prep),
        lap=len(word),
        links=len(P.add((1, P.boundary(SOURCES[shape])))),
    )
