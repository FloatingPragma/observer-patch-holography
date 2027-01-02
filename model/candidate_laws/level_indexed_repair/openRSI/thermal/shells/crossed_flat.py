"""Check the finite equality implications of CROSSED_FLAT.md on measured pairs."""


def component(edges):
    """Undirected component containing 192."""
    seen = {192}
    while True:
        old = len(seen)
        for a, b in edges:
            if a in seen or b in seen:
                seen.update((a, b))
        if len(seen) == old:
            return seen


def nonzero(rows):
    # H(C)=p H(L)+q H(R), both coefficients nonzero.
    # U has value h, V has value (p+q)h.
    u, v = {192, 264}, set()
    while True:
        old = len(u) + len(v)
        for a, b, c, _ in rows:
            if a in u and b in u:
                v.add(c)
            if c in v:
                if a in u:
                    u.add(b)
                if b in u:
                    u.add(a)
        if u & v:
            # h>0, hence p+q=1.
            u.update(v)
            v.update(u)
        if len(u) + len(v) == old:
            assert u == v
            return u


def equal_ends(rows):
    # H(L)=H(R), H(C)+H(D)=2 H(L).
    seen = {192}
    while True:
        old = len(seen)
        for a, b, c, d in rows:
            if a in seen or b in seen:
                seen.update((a, b))
            if (a in seen and c == d) or sum(i in seen for i in (a, c, d)) >= 2:
                seen.update((a, c, d))
        if len(seen) == old:
            return seen


def check(pairs):
    rows = sorted((a, b, c, d) for (a, b), (c, d) in pairs.items())
    assert len(rows) == 1327
    assert all(pairs[b, a] == (d, c) for a, b, c, d in rows)
    core = {x for row in rows for x in row} - {72, 552, 648}
    assert len(core) == 167 and {171, 192, 240, 264, 288, 297, 480, 504} <= core
    assert [row for row in rows if not set(row) <= core] == [
        (72, 552, 288, 648),
        (552, 72, 648, 288),
    ]
    assert nonzero(rows) == core
    # p=0 and q=0 respectively.
    assert pairs[120, 216][0] == 216
    assert component([(b, c) for _, b, c, _ in rows]) == core | {552}
    assert pairs[156, 156][0] == 234
    assert pairs[156, 396][0] == pairs[234, 162][0] == 324
    assert component([(a, c) for a, _, c, _ in rows]) == core | {72}
    # Dependent endpoint rows, first without and then with a nonzero difference.
    assert component(
        [edge for a, b, c, d in rows for edge in ((a, b), (c, d))]
    ) == core | {648}
    assert pairs[192, 192] == (288, 288) and (192, 288) in pairs
    assert equal_ends(rows) == core
    return True
