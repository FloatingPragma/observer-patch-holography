"""Exact local curvature-dimension calculation for the normalized triangle generator."""

from fractions import Fraction as Q


def require(claim, text):
    if not claim:
        raise ValueError(text)


def canonical(d, adjacent=False):
    """First-neighbor degrees and second-neighbor incidences, in angular order."""
    degrees = tuple(5 if adjacent and j == 0 else 6 for j in range(d))
    spokes = [(i,) for i in range(d) if degrees[i] == 6]
    shared = [tuple(sorted((i, (i + 1) % d))) for i in range(d)]
    return degrees, tuple(sorted(spokes + shared))


def geometry(g, x):
    """Read every edge needed by Γ₂(x), without assigning values on the second ring."""
    link = set(g[x])
    d = len(link)
    require(d in (5, 6), "Unexpected center")
    y = min(link, key=lambda i: (g.degree(i), i))
    ring = [y]
    for _ in range(1, d):
        side = set(g[ring[-1]]) & link
        require(len(side) == 2 and side - set(ring), "Broken angular order")
        ring.append(min(side - set(ring)))
    degrees = tuple(g.degree(y) for y in ring)
    seen = {}
    for j, y in enumerate(ring):
        require(
            set(g[y]) & link == {ring[j - 1], ring[(j + 1) % d]}, "Changed cyclic link"
        )
        for z in set(g[y]) - link - {x}:
            seen.setdefault(z, []).append(j)
    signature = degrees, tuple(sorted(map(tuple, seen.values())))
    require(
        signature == canonical(d, degrees[0] == 5) and (d == 6 or degrees[0] == 6),
        "Unrecognized second ring",
    )
    return signature


def direct(signature, values, x=0):
    """Evaluate Γ₂ directly from L and Γ, before moving the center to zero."""
    degrees, fans = signature
    d = len(degrees)
    a = Q(6, d)
    ring = values[:d]
    ell = a * sum(y - x for y in ring)
    gamma = a * sum((y - x) ** 2 for y in ring) / 2
    total = Q()
    for j, y in enumerate(ring):
        adj = [x, ring[j - 1], ring[(j + 1) % d]]
        adj.extend(values[d + k] for k, p in enumerate(fans) if j in p)
        require(len(adj) == degrees[j], "Incident list")
        step = Q(6, len(adj))
        Ly = step * sum(z - y for z in adj)
        Gy = step * sum((z - y) ** 2 for z in adj) / 2
        total += Gy - gamma - (y - x) * (Ly - ell)
    return a * total / 2, ell


def extension(signature, y):
    """Minimizing second-ring values, with x shifted to zero."""
    degrees, fans = signature
    b = [Q(6, v) for v in degrees]
    return list(y) + [
        2 * sum(b[j] * y[j] for j in p) / sum(b[j] for j in p) for p in fans
    ]


def squares(signature, values):
    """Weighted sum of squares for Γ₂−(Lf)²/4 on each of the three motifs."""
    degrees, fans = signature
    d = len(degrees)
    a = Q(6, d)
    b = [Q(6, j) for j in degrees]
    y = values[:d]
    optimum = extension(signature, y)
    out = (
        sum(
            sum(b[j] for j in p) * (values[d + k] - optimum[d + k]) ** 2
            for k, p in enumerate(fans)
        )
        / 4
    )
    if d == 5:
        q = Q(1, 5) * sum((y[i] - 2 * y[i - 1] + y[i - 2]) ** 2 for i in range(5))
    elif d == 6:
        s = [y[i] + y[i + 3] for i in range(3)]
        q = Q(1, 3) * sum((s[i] - s[i - 1]) ** 2 for i in range(3))
        q += Q(1, 2) * (alternating(y)) ** 2
    else:
        raise ValueError("Outside five- and six-sector proof")
    if degrees[0] == 5:
        u = y[0]
        out += Q(4, 20) * u**2
        for v in (y[1], y[-1]):
            out += Q(1, 20) * (v - 2 * u) ** 2 + Q(1, 22) * (v - u) ** 2
    return a * (out + Q(3, 2) * q)


def alternating(y):
    return sum((-1) ** i * x for i, x in enumerate(y))


def reduced(signature, subtract):
    """Reconstruct the small matrix by polarization of the direct definition."""
    d = len(signature[0])

    def entry(y):
        v, z = direct(signature, extension(signature, y))
        return v - z * z * subtract

    basis = [[int(i == j) for j in range(d)] for i in range(d)]
    diag = [entry(u) for u in basis]
    return [
        [
            (entry([x + y for x, y in zip(u, v, strict=True)]) - diag[i] - diag[j]) / 2
            for j, v in enumerate(basis)
        ]
        for i, u in enumerate(basis)
    ]


def pivots(matrix):
    """Exact symmetric elimination, checking every zero pivot has a zero row."""
    m = [row.copy() for row in matrix]
    result = []
    for k in range(len(m)):
        pivot = m[k][k]
        result.append(str(pivot))
        require(pivot >= 0, "Negative pivot")
        if pivot == 0:
            require(not any(m[k][k:]), "Zero pivot with nonzero off-diagonal")
        else:
            for i in range(k + 1, len(m)):
                for j in range(k + 1, len(m)):
                    m[i][j] -= m[i][k] * m[k][j] / pivot
    return result


def certify(signature):
    degrees, fans = signature
    d = len(degrees)
    n = d + len(fans)
    checks = 0
    # Homogeneous quadratics agree iff they agree on these singletons and pairs.
    for i in range(n):
        for j in range(i, n):
            values = [int(k == i or k == j) for k in range(n)]
            value, ell = direct(signature, values)
            require(
                value - ell**2 / 4 == squares(signature, values), "Unequal coefficients"
            )
            checks += 1
    small = reduced(signature, Q())
    excess = reduced(signature, Q(1, 4))
    return dict(
        degrees=degrees,
        second_ring=fans,
        polarization_checks=checks,
        reduced=[list(map(str, row)) for row in small],
        gamma2_pivots=pivots(small),
        excess_pivots=pivots(excess),
    )
