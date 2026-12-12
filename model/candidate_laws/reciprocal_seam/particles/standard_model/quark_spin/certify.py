"""Integer checks for the two conjugate projections and all signed chart products."""

from collections import Counter

import numpy as np

from ....openwave.row_12.closed_components.measure import require


def characters(mul, vertices):
    """Write twice the slow doublet character as a + b√5 from element orders."""
    identity = np.arange(120)
    step = np.zeros(120, dtype=int)
    order = np.zeros_like(step)
    for k in range(1, 11):
        step = mul[step, identity]
        order[(step == 0) & (order == 0)] = k
    require(
        Counter(order) == {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24},
        "lift orders",
    )
    # The 12 vertex turns and their signed partners have distinct orders 5 and 10.
    require(np.all(order[vertices] == 5), "order five")
    inverse = np.argmin(mul, axis=1)
    orbit = {mul[mul[g, vertices[0]], inverse[g]] for g in identity}
    require(orbit == set(vertices), "vertex conjugacy class")
    chi = np.zeros((120, 2), dtype=np.int64)
    for i in identity:
        if order[i] == 5:
            chi[i] = (-1, -1 if i in orbit else 1)
        elif order[i] != 10:
            chi[i] = {1: (4, 0), 2: (-4, 0), 3: (-2, 0), 4: (0, 0), 6: (2, 0)}[order[i]]
    chi[order == 10] = -chi[mul[1, order == 10]]
    a, b = chi.T
    require(np.array_equal(chi[mul[1]], -chi), "central character")
    require(a @ a == 5 * (b @ b) == 240 and a @ b == 0, "orthogonal irreducibles")
    return a, b


def certify(mul, vertices, dst, sign, action, chars):
    """Check a signed group action, spectral support and both projectors without rounding."""
    for g in range(120):
        require(np.array_equal(dst[g, dst], dst[mul[g]]), "address product")
        require(
            np.array_equal(sign[g, dst] * sign, sign[mul[g]]), "orientation product"
        )
    n = action.shape[-1]
    k = action[vertices].sum(axis=0)
    unit = np.eye(n, dtype=np.int64)
    require(np.array_equal(k, k.T), "turn sum adjoint")
    square = k @ k
    # Annihilating polynomial. Every intermediate entry is bounded by
    # (12+12)(12+2)(12+3)12(144+48+16)(144+72+36) < 2^32.
    polynomial = (k - 12 * unit) @ (k - 2 * unit) @ (k + 3 * unit) @ k
    polynomial = (
        polynomial @ (square - 4 * k - 16 * unit) @ (square + 6 * k - 36 * unit)
    )
    require(not polynomial.any(), "spectrum enclosure")
    # P=(A+√5 B)/120. Its conjugate switches the sign of B.
    a, b = chars
    A = np.einsum("i,ijk->jk", a, action)
    B = np.einsum("i,ijk->jk", b, action)
    eq = np.array_equal
    require(eq(A, A.T) and eq(B, B.T), "projector adjoint")
    require(
        eq(A @ A + 5 * (B @ B), 120 * A) and eq(A @ B + B @ A, 120 * B), "idempotence"
    )
    require(eq(A @ A, 5 * (B @ B)) and eq(A @ B, B @ A), "orthogonal conjugate")
    require(eq(k @ A, -3 * A - 15 * B) and eq(k @ B, -3 * B - 3 * A), "spectral value")
    require(eq(action[1] @ A, -A) and eq(action[1] @ B, -B), "full turn")
    rank = int(np.trace(A)) // 120
    require(np.trace(A) == 120 * rank and np.trace(B) == 0, "integer rank")
    # Identity of the eigenspaces, not just inclusion. The residual square vanishes
    # precisely on their sum. The integer rank is bounded below by one modular rank.
    nullity = n - modular_rank(square + 6 * k - 36 * unit)
    require(nullity == 2 * rank, "total rank at the conjugate roots")
    if rank:
        require(
            eq(np.diag(A) * n, np.full(n, 120 * rank)) and not np.diag(B).any(),
            "same addresses",
        )
        for g, d in enumerate(action):
            require(eq(d @ A, A @ d) and eq(d @ B, B @ d), "all chart changes")
            require(
                4 * np.trace(d @ A) == 120 * rank * a[g]
                and 4 * np.trace(d @ B) == 120 * rank * b[g],
                "fringe",
            )
            # On each sector D(g)+D(g)^-1 = chi(g) I. For nonidentity g this
            # excludes eigenvalue one on BOTH sectors, including arbitrary loops.
            t = d + d.T
            require(
                eq(2 * t @ A, a[g] * A + 5 * b[g] * B)
                and eq(2 * t @ B, a[g] * B + b[g] * A),
                "unitary quadratic",
            )
            if g:
                require((a[g], b[g]) != (4, 0), "faithfulness")
    return rank


def modular_rank(matrix):
    p = 1009
    m = matrix.copy() % p
    row = 0
    for col in range(m.shape[1]):
        candidates = np.flatnonzero(m[row:, col])
        if not len(candidates):
            continue
        pivot = row + int(candidates[0])
        m[[row, pivot]] = m[[pivot, row]]
        m[row] = m[row] * pow(int(m[row, col]), -1, p) % p
        m[row + 1 :] = (m[row + 1 :] - m[row + 1 :, col, None] * m[row]) % p
        row += 1
    return row
