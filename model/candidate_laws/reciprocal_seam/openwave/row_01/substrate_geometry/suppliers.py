"""Exact material matrix units with two integer link translations in units l-u."""

from itertools import product

V, R, G, B, U, L, D = range(7)
blocks = ((V,), (R, G, B), (U, L), (D,))
suppliers = tuple(product((U, L), repeat=2))
words = tuple(product(range(7), suppliers))
s = (U, U), (L, U), (L, L)
pairs = [((U, s[j]), (L, s[j - 1])) for j in (1, 2)]
unused = [w for w in words if w[0] in (U, L) and all(w not in p for p in pairs)]


def stock(i):
    # Coefficients of c, u and g = l-u in one response.
    return int(i in (R, G, B)), (0, 0, 0, 0, 1, 1, 2)[i], int(i in (L, D))


def lift(i, j):
    """Map input to (output, B-outward change, C-outward change)."""
    if i in (U, L):
        edges = [(p[i - U], p[j - U]) for p in pairs]
    else:
        edges = [((i, t), (j, t)) for t in suppliers]
        if i == V:
            edges.extend((w, w) for w in unused)
    return {x: (y, y[1][0] - x[1][0], y[1][1] - x[1][1]) for y, x in edges}


def compose(a, b):
    return {x: (z, h + r, k + t) for x, (y, h, k) in b.items() if y in a
            for z, r, t in [a[y]]}


def verify():
    units = {(i, j): lift(i, j) for group in blocks for i, j in product(group, repeat=2)}
    diagonal = [x for i in range(7) for x in units[i, i]]
    assert len(diagonal) == len(set(diagonal)) == len(words) == 28
    for (i, j), a in units.items():
        assert {y: (x, -h, -k) for x, (y, h, k) in a.items()} == units[j, i]
        for (m, n), b in units.items():
            assert compose(a, b) == (units[i, n] if j == m else {})
        for x, (y, h, k) in a.items():
            # Each coordinate's divergence change equals its own charge change.
            assert h * k == 0
            for old, new, shift in zip((x[0], *x[1]), (y[0], *y[1]), (-h-k, h, k)):
                assert tuple(p-q for p, q in zip(stock(new), stock(old))) == (0, 0, shift)
        if i == j:
            assert a[j, s[1]] == ((j, s[1]), 0, 0)
    assert units[L, U][U, s[1]] == ((L, s[0]), -1, 0)
    assert units[U, L][L, s[1]] == ((U, s[2]), 0, 1)
    assert stock(L) != stock(U)  # An uncompensated flip requires g=0.
    print(f"{len(words)} inputs, {len(units)} adjoints, {len(units)**2} products, "
          f"{sum(map(len, units.values()))} transitions checked")


if __name__ == "__main__":
    verify()
