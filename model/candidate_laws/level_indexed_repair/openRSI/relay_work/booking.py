"""How much hidden endpoint delay restores a static line on the tight circuit?"""

from collections import Counter
from itertools import product

# Integer millionths of the supplied fine unit.
U = 10**6
RING = (38, 23, 10, 3, 8, 21)
EDGES = tuple(zip(RING, RING[1:] + RING[:1]))


def signs():
    # Bounding the correction for every possible orientation. Treat h as
    # a change to half the receipt-minus-issue offset at one home.
    lengths = (40010,) + (40000,) * 5
    for s in product((-1, 1), repeat=6):
        total = sum(d * m for d, m in zip(lengths, s, strict=True))
        if total < 0:
            continue
        coeff = tuple(s[i - 1] + s[i] for i in range(6))
        positive = sum(max(0, z) for z in coeff)
        absolute = sum(map(abs, coeff))
        assert total >= 10
        # At fixed dates a charge c at each end changes an edge by
        # -(c_u+c_v). With separate lists add h_u+h_v, |h|<1/2.
        assert 2 * total >= 5 * positive
        assert 2 * total >= 3 * positive + absolute
        # If intake starts at most k before a preceding issue, then
        # c-h <= (1+k)/2. On negative coefficients use h-c < 1/2.
        assert 2 * total >= 4 * positive + (absolute - positive)
        if total == 10:
            assert sum(s) == 0 and positive <= 4 and absolute <= 8
        else:
            assert total >= 79990


def line(books, payer, dates, p):
    # p=0 retains all local gaps. As p approaches 1/2, preserve
    # separate lists. Build both realizations with the very same costs.
    assert 0 <= p < U // 2
    h = Counter({23: -p, 10: -p, 8: p, 21: p})
    charge = 5 * U // 2 - 2 * p
    c = Counter({23: charge, 10: charge, 19: U})
    pos = {38: 0}
    for i, (a, b) in enumerate(EDGES):
        length = (40010 if i == 0 else 40000) * U + h[a] + h[b] - c[a] - c[b]
        assert length > 0
        x = pos[a] + (length if i < 3 else -length)
        assert pos.setdefault(b, x) == x
    pos[40] = pos[23] - (40000 * U + h[23] - c[23])
    pos[19] = pos[8] + 40000 * U + h[8] - c[19]
    assert len(set(pos.values())) == len(books) == 8
    # Symmetric overhead c on dispatch and c on receipt. A translation
    # of each local origin by +c gives an intake-only accounting.
    peer_dates = {}
    early = []
    for u, word in books.items():
        local = [
            stamp * U + (h[u] if code >= 3 else -h[u])
            for code, stamp in zip(word, dates[u], strict=True)
        ]
        assert all(a < b for a, b in zip(local, local[1:]))
        for receipt in (False, True):
            shifts = {
                local[i] - dates[u][i] * U
                for i, code in enumerate(word)
                if (code >= 3) == receipt
            }
            assert shifts == {h[u] if receipt else -h[u]}
        if u in RING:
            # A concealed arrival can precede the issue immediately
            # before the receipt. Measure the largest lead required.
            gap = min(
                local[i + 1] - local[i]
                for i, (a, b) in enumerate(zip(word, word[1:]))
                if a < 3 <= b
            )
            assert gap == U + 2 * h[u]
            early.append(2 * c[u] - gap)
        peer_dates[u] = local
    assert max(early) == 4 * U - 2 * p
    assert max(c.values()) == charge
    for (v, j), (u, i) in payer.items():
        stamp = peer_dates[v][j - 1] - peer_dates[u][i - 1]
        flight = abs(pos[u] - pos[v])
        assert stamp == flight + c[u] + c[v]
        assert stamp + c[v] - c[u] == flight + 2 * c[v]
    return len(payer)
