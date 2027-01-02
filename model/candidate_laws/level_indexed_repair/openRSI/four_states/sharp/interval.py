"""Sharp four-state bound at deterministic complexity five, final two words.

Run python3 -IBS interval.py with assertions enabled. See INTERVAL.md
for the inequalities. Boxes are closed real intervals with integer
endpoints in units 1/N. No probability is assumed to be on this grid.
"""

from collections import Counter

N = 10**7
X = N * 1024 // 3125
SLOPES = tuple(
    i * N // 100 for i in (0, 20, 30, 40, 50, 60, 70, 80, 90, 100, 150, 200, 300)
)
TRANSFER_SLOPES = tuple(i * N // 10 for i in range(1, 8))


def ceil(n, d=N):
    """Round an upper bound up, using only integer division."""
    return -(-n // d)


def corner(a, q):
    """Upper bound for max_{0<=z<=1} (1-z)(a+z q), in units of 1/N."""
    return a if a >= q else ceil((a + q) ** 2, 4 * q)


def cap(lo):
    """Upper bound for b(1-b) when b>=lo."""
    return ceil(lo * (N - lo)) if lo > N // 2 else N // 4


def first(box, owner):
    """0100101. Owner 0 means 01203 and owner 1 means 01223."""
    (b, B), (u, U), (t, T), (ell, L), (v, V) = box
    b = max(t, b, u)
    t = max(t, u)
    U = min(U, B, T)
    T = min(T, B)
    L = min(L, T)
    if b > B or u > U or t > T or ell > L or v > V:
        return 1
    c = cap(b)
    if owner == 0:
        a, A, d, D = t, T, ell, L
    else:
        a, A, d, D = ell, L, t, T
    if a + X * N // B > N or d + u * N // B > N:
        return 2
    V = min(V, T, ceil(B * (U - X), U))
    if v > V:
        return 3
    m = ceil(U * (B - v), B)
    if m < X:
        return 4
    # If M5 > 1-X, only A can own 01. Lower-bound probabilities of 0.
    need = b if b > N - X else 0
    pA = max(need, X * N // m, X * N // U, a + X * N // B, a * N // B)
    pD = max(u * N // T, u * N // B + d, d * N // B)
    if max(pA, pD) > N:
        return 5
    q4A = N - pA
    q4D = N - pD
    q4C = min(B, N - (X + v) * N // B)
    # Expanding the return at A (block 010), then at D (block 0).
    if max(corner(D, N - pD), corner(V, N - v * N // B)) < X:
        return 6
    if max(corner(A, q4A), corner(V, q4C)) < u:
        return 7
    for r in SLOPES:
        # 0 from A, scoring q1+r*q6.
        if X * N + r * need > max(
            (U + r) * (N - pA),
            (U + r) * (N - pD),
            m * N + r * (N - v * N // B),
            (c + r) * N,
        ):
            return 11
        # 0 from A, scoring q1+r*q4.
        if X * N + r * a > max(
            min(U * (N - pA), (N - a) * N - X * N * N // B) + r * q4A,
            min(U * (N - pD), (N - d) * N - u * N * N // B) + r * q4D,
            (m * N + r * (N - (v + m) * N // B) if r < B else X * N + r * q4C),
            c * N + r * B,
        ):
            return 8
        # 010 from A. The return to A cannot exceed corner(a,r).
        gA = min(A * N + r * (N - pA), corner(A, r) * N)
        valB = max(r * N, c * N + r * B)
        if X * N + r * a > max(
            gA, D * N + r * (N - pD), V * N + r * (N - v * N // B), valB
        ):
            return 9
        # 0 from D. The analogous return bound is corner(d,r).
        if u * N + r * d > max(
            A * N + r * q4A, corner(D, r) * N, V * N + r * q4C, c * N + r * B
        ):
            return 10
    return 0


def second(box, mode):
    """0110111. Modes 0, 1 and 2 refer to owners 01203, 01102 and 01123."""
    (b, B), (u, U), (t, T), (v, V), (ell, L), (j, J) = box
    b = max(b, t, u)
    t = max(t, u)
    T = min(T, B)
    U = min(U, T)
    L = min(L, T)
    V = min(V, T)
    if b > B or t > T or u > U or ell > L or v > V:
        return 1
    if mode == 2:
        a, A, d, D = ell, L, t, T
    else:
        a, A, d, D = t, T, ell, L
    if mode == 0:
        w, W, f, G = j, min(J, U), u, U
    else:
        w, W, f, G = u, U, j, min(J, U)

    # The 11,10,0 and 110,10,0,111 prefix bounds.
    V = min(V, ceil(B * (U - X), U), ceil(B * (T - X), T) - w)
    G = min(G, ceil(T * (B - d), B))
    D = min(D, ceil(B * (T - f), T))
    W = min(W, ceil(B * (T - X), T) - v)
    m = min(ceil(U * (B - v), B), B - w - v, ceil(T * (B - w - v), B))
    if min(V - v, D - d, G - f, W - w, m - X) < 0:
        return 2
    p = min(N - X * N // m, N - X * N // B - a, N - a * N // B)
    if p < 0:
        return 3
    c = cap(b)
    # Upper bounds on probabilities of 1 at C and D.
    pC = N - v * N // B
    pD = N - d * N // B
    if max(corner(V, pC), corner(D, pD)) <= X:
        return 4
    if mode and max(corner(ceil(T * p), A), corner(G, D)) <= X:
        return 5

    # One 1 from C or D transfers bounds on q3+r*q6 to q2+r*q5.
    uc5 = ud5 = N
    for r in TRANSFER_SLOPES:
        top = max(A * N + r * p, V * N + r * pC, D * N + r * pD, r * N, c * N + r * B)
        ud5 = min(ud5, ceil(pD * top - f * N * N, r * N))
        uc5 = min(uc5, ceil(pC * top - w * N * N, r * N))
    if min(uc5, ud5) < 0:
        return 10

    for r in SLOPES:

        def score(lo, hi, k):
            # N² times the upper bound for z+r*(1-(k+z)/B).
            z = hi if r < B else lo
            return z * N + r * (N - (k + z) * N // B)

        goal = X * N + r * a
        # 011 from A.
        if goal > max(
            min(A * N + r * p, corner(A, r) * N),
            V * N + r * pC,
            D * N + r * pD,
            r * N,
            c * N + r * B,
        ):
            return 6
        # 0 from A.
        if goal > max(
            max(B, r) * p,
            score(X, m, v + w),
            score(0, min(m, B - f - d), f + d),
            c * N + r * B,
        ):
            return 7
        # 01 from A.
        if goal > max(
            max(B, r) * p,
            min(score(w, W, v), W * N + r * uc5),
            min(score(f, G, d), G * N + r * ud5),
            r * N,
            c * N + r * B,
        ):
            return 8
        # 1 from C.
        if X * N + r * w > max(
            T * p + r * A, W * N + r * V, G * N + r * D, c * max(N, r)
        ):
            return 9
    return 0


def prove(test, owner, box, weights):
    """Every leaf must give a contradiction before any interval runs out of room."""
    todo = [box]
    counts = Counter()
    while todo:
        box = todo.pop()
        reason = test(box, owner)
        if reason:
            counts[reason] += 1
            continue
        axis = max(range(len(box)), key=lambda i: (box[i][1] - box[i][0]) * weights[i])
        a, b = box[axis]
        mid = (a + b) // 2
        assert a < mid < b, box
        for child in ((a, mid), (mid, b)):
            todo.append(box[:axis] + [child] + box[axis + 1 :])
    return sum(counts.values())


def check():
    assert X * 3125 == N * 1024
    for mode, owners in enumerate(("01203", "01223")):
        box = [(X, N), (X, N - X), (X, N - X), (0, N - X), (0, N - X)]
        leaves = prove(first, mode, box, (5, 5, 5, 3, 5))
        assert leaves == (3779, 1157)[mode]
        print("0100101", owners, leaves, "leaves")
    for mode, owners in enumerate(("01203", "01102", "01123")):
        box = [(X, N), (X, N - X if mode else N), (X, N), (0, N), (0, N), (0, N)]
        leaves = prove(second, mode, box, (2, 2, 2, 1, 2, 1))
        assert leaves == (2633, 106, 549)[mode]
        print("0110111", owners, leaves, "leaves")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
