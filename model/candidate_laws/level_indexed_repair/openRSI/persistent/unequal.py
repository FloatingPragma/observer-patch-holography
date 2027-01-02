"""Checks for UNEQUAL.md. Run with python3 -IBS unequal.py."""

from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import lcm, pi, prod, sqrt
from random import Random


def dot(x, y):
    return sum(a.conjugate() * b for a, b in zip(x, y))


def norm2(x):
    return sum(abs(a) ** 2 for a in x)


def tails(d, K):
    """Lists Pi_0, ..., Pi_m and M_0, ..., M_m and G_0, ..., G_m."""
    n = [*d, K]
    P = [prod(n[j:]) for j in range(len(n))]
    M = [max(n[j:]) for j in range(len(n))]
    return P, M, [p // x for p, x in zip(P, M)]


def explicit(d, K, errors, own):
    """delta, B and the explicit upper bound. Index j = 0 is the first event."""
    _, _, G = tails(d, K)
    delta = B = 0.0
    for j, e in enumerate(errors):
        omega = sum(sqrt(d[i] * errors[i]) for i in own[j])
        delta += min(
            2 * sqrt(G[j]),
            sqrt((d[j] - 1) * G[j + 1] * e) + 2 * sqrt(G[j]) * omega,
        )
        B += sqrt(d[j] * e) + 2 * omega
    return delta, B, 2 * delta + delta**2 + min(2 * B, 1)


def numbers(d, K, j, eps, second):
    """q, s, L, kappa, p of the example and the factor mu, as exact numbers."""
    later = d[j + 1 :]
    M, ell, H = max([*later, K]), lcm(1, *later), sum(later)
    q = max(K, 2 * H) if second else ell * max(1, M // ell)
    s = min(q, d[j] // 2)
    L = d[j] // s
    mu = min(F(1, 4), F(M, 8 * H)) if second else min(F(1), F(M, ell))
    return q, s, L, min(q, K - 1), min(F(1, 11), L * F(eps) / 2), mu


def comparison(d, K, j, eps, second, constant=66):
    """Exact test of constant * nu^2 * p * Gamma >= mu * A_j."""
    q, s, L, kappa, p, mu = numbers(d, K, j, eps, second)
    P, M, G = tails(d, K)
    A = min(eps * d[j] * G[j + 1], F(P[j + 1]))
    W = prod(d[j + 1 :])
    assert 2 * q > M[j + 1] and L >= 2 and d[j] < 2 * L * s <= 2 * d[j]
    assert (1 - p) / p * L * (L * s * W) * q / kappa >= 40
    gamma = F(kappa * s * W, q) / (4 if second else 1)
    return constant * p * gamma >= mu * A


def arithmetic(rng, samples=4000):
    for _ in range(samples):
        m, top = rng.randint(1, 8), rng.choice((3, 4, 6, 12, 200))
        d = [rng.randint(2, top) for _ in range(m)]
        K = rng.randint(2, rng.choice((2, 4, 30, 3000)))
        P, M, G = tails(d, K)
        for j in range(1, m + 1):
            assert 2 * G[j] <= G[j - 1] <= P[j] and G[j] <= P[j]
        Q = max(d[j] * G[j + 1] for j in range(m))
        assert Q <= prod(d) and (Q == prod(d)) == all(K >= x for x in d[1:])
        eps = F(1, rng.choice((1, 2, 5, 30, 10**3, 10**6)))
        A = [min(eps * d[j] * G[j + 1], F(P[j + 1])) for j in range(m)]
        t = max(i for i in range(1, m + 1) if [*d, K][i] == M[1])
        for i in range(m):
            first = 0 if i < t else t
            assert A[i] * 2 ** (i - first) <= A[first]
        for j in range(m):
            assert comparison(d, K, j, eps, False)
            if j < m - 1:
                assert comparison(d, K, j, eps, True)
                ell = lcm(*d[j + 1 :])
                rho = max(F(M[j + 1], ell), F(1, 8 * (m - 1 - j)))
                both = [numbers(d, K, j, eps, v)[-1] for v in (False, True)]
                assert max(both) >= min(1, rho)
                if ell > M[j + 1] and top <= 12:
                    big = lcm(*range(1, max(d[1:]) + 1))
                    assert rho >= min(1, F(3, big))
        # Summation with different errors and random families.
        errors = [10 ** -rng.uniform(0, 8) for _ in d]
        family = [rng.randrange(3) for _ in d]
        own = [[i for i in range(j) if family[i] == family[j]] for j in range(m)]
        sigma = sum(sqrt(min(errors[j] * d[j] * G[j + 1], P[j + 1])) for j in range(m))
        delta, B, bound = explicit(d, K, errors, own)
        assert delta <= (6 + 2 * sqrt(2)) * sigma * (1 + 1e-12)
        assert min(2 * B, 1) <= 5 * sigma * (1 + 1e-12)
        assert bound <= 23 * sigma + 78 * sigma**2
    # The constant 66 is attained, and 65 fails.
    assert comparison((3, 3), 2, 0, F(1), False)
    assert not comparison((3, 3), 2, 0, F(1), False, constant=65)
    return samples


def random_basis(n, rng):
    out = []
    while len(out) < n:
        v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        for _ in range(2):
            for b in out:
                c = dot(b, v)
                v = [x - c * y for x, y in zip(v, b)]
        r = sqrt(norm2(v))
        out.append([x / r for x in v])
    return out


def string_norm(measurements, n, rng, signs=None):
    """Squared norm of sum_a c(a) E^r ... E^1 by power iteration on C^n.

    A measurement is a list of outcomes, an outcome a list of orthonormal vectors."""
    shape = [len(E) for E in measurements]
    c = signs or {a: exp(2j * pi * rng.random()) for a in product(*map(range, shape))}

    def project(vectors, v):
        out = [0j] * n
        for b in vectors:
            z = dot(b, v)
            out = [x + z * y for x, y in zip(out, b)]
        return out

    def column(v):
        level = {(): v}
        for E in measurements:
            level = {
                (*a, b): project(E[b], w)
                for a, w in level.items()
                for b in range(len(E))
            }
        return [sum(c[a] * w[i] for a, w in level.items()) for i in range(n)]

    cols = [column([1.0 if i == k else 0.0 for i in range(n)]) for k in range(n)]
    v = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
    value = 0.0
    for _ in range(60):
        w = [sum(cols[k][i] * v[k] for k in range(n)) for i in range(n)]
        value = norm2(w) / norm2(v)
        v = [dot(cols[k], w) for k in range(n)]
    return value


def strings(rng):
    worst = 0.0
    for shape in ((2, 2), (3, 2), (2, 3, 2), (2, 2, 2, 2), (3, 3), (2, 4, 2)):
        for _ in range(4):
            n, E = 4, []
            for k in shape:
                basis = random_basis(n, rng)
                E.append([basis[b::k] for b in range(k)])
            value = string_norm(E, n, rng)
            worst = max(worst, value * max(shape) / prod(shape))
    assert worst <= 1 + 1e-9
    # Two yes-no tests in mutually unbiased bases attain the bound 2.
    h = 1 / sqrt(2)
    E = [[[[1, 0]], [[0, 1]]], [[[h, h]], [[h, -h]]]]
    E = [[[[complex(x) for x in v] for v in b] for b in M] for M in E]
    c = {(0, 0): 1, (0, 1): 1, (1, 0): 1, (1, 1): -1}
    value = string_norm(E, 2, rng, c)
    assert abs(value - 2) < 1e-9  # leaving out both numbers would claim 1
    return worst


def largest_violation(vectors):
    """max and min over subsets of |sum|^2 - sum |.|^2, by a Gray code."""
    n = len(vectors)
    g = [[2 * dot(x, y).real for y in vectors] for x in vectors]
    inside, field, value, high, low = [False] * n, [0.0] * n, 0.0, 0.0, 0.0
    for step in range(1, 2**n):
        i = (step & -step).bit_length() - 1
        sign = -1 if inside[i] else 1
        value += sign * (field[i] - (g[i][i] if inside[i] else 0))
        inside[i] = not inside[i]
        row = g[i]
        for r in range(n):
            field[r] += sign * row[r]
        high, low = max(high, value), min(low, value)
    return high, low


def experiment(d, K, rng):
    """System with basis labels, one register per event, unsharp register readings.

    An event reads the label modulo d_j. It is followed by an imperfect copy into
    its register. Returns the largest violation and the explicit bound."""
    m, size = len(d), max(*d, K)
    unitaries = [random_basis(size, rng) for _ in range(m + 1)]
    copies, noise, regs = [], [], list(product(*map(range, d)))
    for n in d:
        scale = 10 ** -rng.uniform(0, 4)
        rows = []
        for x in range(size):
            row = [scale * complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
            row[x % n] += 1
            r = sqrt(norm2(row))
            rows.append([z / r for z in row])
        copies.append(rows)
        noise.append(rng.choice((0.0, 10 ** -rng.uniform(1, 5))))

    def step(state, j):
        """Unitary on the system before event j. Keys are (label, registers)."""
        out = {}
        for (x, r), z in state.items():
            for y in range(size):
                key = (y, r)
                out[key] = out.get(key, 0) + z * unitaries[j][y][x]
        return out

    def read(state, n, b):
        return {key: z for key, z in state.items() if key[0] % n == b}

    def copy(state, j):
        return {
            (x, (*r, c)): z * copies[j][x][c]
            for (x, r), z in state.items()
            for c in range(d[j])
        }

    family = [rng.randrange(2) for _ in d]
    own = [[i for i in range(j) if family[i] == family[j]] for j in range(m)]
    start = {(0, ()): 1.0 + 0j}
    errors = []
    for j in range(m):
        level = [start]
        for i in range(j):
            level = [step(v, i) for v in level]
            if i in own[j]:
                level = [read(v, d[i], b) for v in level for b in range(d[i])]
            level = [copy(v, i) for v in level]
        error = 0.0
        for v in level:
            v = step(v, j)
            for b in range(d[j]):
                for (_, r), z in copy(read(v, d[j], b), j).items():
                    right = 1 - noise[j] if r[-1] == b else noise[j] / (d[j] - 1)
                    error += abs(z) ** 2 * (1 - right)
        errors.append(error)
    level = [start]
    for j in range(m):
        level = [
            copy(read(v, d[j], b), j)
            for v in (step(v, j) for v in level)
            for b in range(d[j])
        ]
    level = [step(v, m) for v in level]
    keys, high, low = list(product(range(size), regs)), 0.0, 0.0
    for k in range(K):
        part = [x for x in keys if x[0] % K == k]
        up, down = largest_violation([[v.get(x, 0j) for x in part] for v in level])
        high, low = high + up, low + down
    return max(high, -low), explicit(d, K, errors, own)[2]


def example(d, K, j, eps, second, rng, grid=48):
    """The experiment of the lower bound, built and tested vector by vector."""
    q, s, L, kappa, p, mu = numbers(d, K, j, eps, second)
    later, W, nu = d[j + 1 :], prod(d[j + 1 :]), 0.5 if second else 1
    p = float(p)
    while True:  # random groups until at least the share nu of the pairs is regular
        basis = [[complex(x == y) for y in range(q)] for x in range(q)]
        where = {(u, ()): u for u in range(s)}
        chain = []
        for n in later:
            order = list(range(q))
            rng.shuffle(order)
            place = {x: i for i, x in enumerate(order)}
            new, groups = [], q // n
            for c in range(groups):
                old = [basis[order[c * n + a]] for a in range(n)]
                for b in range(n):
                    w = [exp(2j * pi * a * b / n) / sqrt(n) for a in range(n)]
                    new.append([dot([z.conjugate() for z in w], x) for x in zip(*old)])
            rest = [basis[x] for x in order[groups * n :]]
            chain.append([new[b::n] + (rest if b == 0 else []) for b in range(n)])
            where = {
                (u, (*a, b)): place[x] // n * n + b
                for (u, a), x in where.items()
                if place[x] < groups * n
                for b in range(n)
            }
            basis = new + rest
        if len(where) >= nu * s * W and (0, (0,) * len(later)) in where:
            break
    t = [
        [
            sum(exp(2j * pi * k * x / q) * basis[x][y] for x in range(q)) / sqrt(q)
            for y in range(q)
        ]
        for k in range(kappa)
    ]
    # A vector is a pair (part in C^kappa, L rows of C^q).
    psi = (
        [sqrt((1 - p) / kappa) + 0j] * kappa,
        [
            [sqrt(p / (s * L)) * exp(2j * pi * l / L) * (u < s) for u in range(q)]
            for l in range(L)
        ],
    )

    def flat(v):
        return [*v[0], *(z for row in v[1] for z in row)]

    def event_j(v):
        out = [([0j] * kappa, [[0j] * q for _ in range(L)]) for _ in range(L * s)]
        for l, u in product(range(L), range(s)):
            out[l * s + u][1][l][u] = v[1][l][u]
        out[0] = (list(v[0]), out[0][1])
        for l, u in product(range(L), range(s, q)):
            out[0][1][l][u] = v[1][l][u]
        return out

    def eta_part(v):
        return [sum(row[x] for row in v[1]) / sqrt(L) for x in range(q)]

    def event_later(v, E):
        c, out = eta_part(v), []
        for b, vectors in enumerate(E):
            w = [0j] * q
            for f in vectors:
                z = dot(f, c)
                w = [x + z * y for x, y in zip(w, f)]
            if b:
                out.append(([0j] * kappa, [[x / sqrt(L) for x in w]] * L))
            else:
                shift = [(x - y) / sqrt(L) for x, y in zip(w, c)]
                rows = [[x + y for x, y in zip(row, shift)] for row in v[1]]
                out.append((list(v[0]), rows))
        return out

    def record_j(v, l, u):
        """pi |l><l| pi times |e_u><e_u|, for (l, u) different from (0, 0)."""
        column = [v[1][r][u] for r in range(L)]
        z = column[l] - sum(column) / L
        out = [[0j] * q for _ in range(L)]
        for r in range(L):
            out[r][u] = z * ((r == l) - 1 / L)
        return [0j] * kappa, out

    first = event_j(psi)
    error = correct = 0.0
    zero = flat(first[0])
    for l, u in product(range(L), range(s)):
        v = first[l * s + u]
        if (l, u) != (0, 0):
            correct += dot(flat(v), flat(record_j(v, l, u))).real
            zero = [x - y for x, y in zip(zero, flat(record_j(first[0], l, u)))]
    correct += dot(flat(first[0]), zero).real
    error = 1 - correct
    assert -1e-12 < error <= eps + 1e-12
    if len(zero) < 200:  # the records commute with later events and with the last test
        r = random_basis(2, rng)[0]
        v = (
            [r[0]] * kappa,
            [[r[1] * exp(1j * (x + 3 * l * l)) for x in range(q)] for l in range(L)],
        )
        for l, u in product(range(L), range(s)):
            if (l, u) != (0, 0):
                assert max(map(abs, eta_part(record_j(v, l, u)))) < 1e-12
                for E in chain:
                    for a, b in zip(
                        event_later(v, E), event_later(record_j(v, l, u), E)
                    ):
                        gap = [x - y for x, y in zip(flat(record_j(a, l, u)), flat(b))]
                        assert norm2(gap) < 1e-20
    alone = psi
    for E in chain:  # the other family alone: every outcome before the last test is 0
        branches = event_later(alone, E)
        assert sum(norm2(flat(v)) for v in branches[1:]) < 1e-20
        alone = branches[0]
    level = {(l * s + u, ()): first[l * s + u] for l, u in product(range(L), range(s))}
    for E in chain:
        level = {
            (b, (*a, c)): w
            for (b, a), v in level.items()
            for c, w in enumerate(event_later(v, E))
        }
    n = L * s * W
    beta = sqrt(p / (2 * L * q * n))
    regular = [x for x in level if (x[0] % s, x[1]) in where]
    assert len(level) == n and len(regular) >= max(2, nu * n)
    regular.sort(key=lambda x: (x[0], x[1]) != (0, (0,) * len(later)))
    total = 0.0
    for k in range(kappa):
        pairs = []
        for x in regular:
            v = level[x]
            pairs.append((v[0][k] / sqrt(2), dot(t[k], eta_part(v)) / sqrt(2)))
        assert all(abs(abs(b) - beta) < 1e-12 for _, b in pairs)
        assert all(abs(a) < 1e-12 for a, _ in pairs[1:])
        best = 0.0
        for step in range(grid):
            turn = exp(-2j * pi * step / grid)
            z = [a + turn * b for a, b in pairs]
            kept = [z[0]] + [x for x in z[1:] if (z[0].conjugate() * x).real > 0]
            best = max(best, abs(sum(kept)) ** 2 - norm2(kept))
        total += best
    weight = nu**2 * p * kappa * s * W / q
    assert total >= sqrt((1 - p) * weight) / (4 * pi) + weight / (8 * pi**2)
    P, _, G = tails(d, K)
    x = float(mu) * min(eps * d[j] * G[j + 1], P[j + 1])
    assert total >= 0.009 * sqrt(x) + 0.00019 * x
    errors = [0.0] * len(d)
    errors[j] = max(error, 0)
    own = [[i for i in range(r) if i != j] if r != j else [] for r in range(len(d))]
    assert total <= explicit(d, K, errors, own)[2]
    return total


def conditions():
    """Two exact controls with error zero. Each drops one commutation condition."""
    half = F(1, 2)
    Z = [[[1, 0], [0, 0]], [[0, 0], [0, 1]]]
    X = [[[half, half], [half, half]], [[half, -half], [-half, half]]]
    one = [[1, 0], [0, 1]]

    def act(A, B, v):  # (A tensor B) v for v[x][y]
        return [
            [
                sum(A[x][a] * B[y][b] * v[a][b] for a in (0, 1) for b in (0, 1))
                for y in (0, 1)
            ]
            for x in (0, 1)
        ]

    def square(v):
        return sum(z * z for row in v for z in row)

    bell = [[1, 0], [0, 1]]  # squared norm 2
    for b in (0, 1):  # both records are perfect on their own families
        v = act(Z[b], one, bell)
        assert act(Z[b], one, v) == v
        v = act(one, X[b], bell)
        assert act(X[b], one, v) == v
    largest = F(0)
    for mask in range(256):
        chosen = [x for i, x in enumerate(product((0, 1), repeat=3)) if mask >> i & 1]
        vs = [
            act(one, Z[k], act(one, X[b], act(Z[a], one, bell))) for a, b, k in chosen
        ]
        add = [[sum(v[x][y] for v in vs) for y in (0, 1)] for x in (0, 1)]
        largest = max(largest, abs(square(add) - sum(map(square, vs))) / 2)
    assert largest == half  # the records Z and X of the same qubit do not commute
    assert explicit((2, 2), 2, (0, 0), ([], []))[2] == 0  # so the bound fails here
    for d in (2, 3, 7):  # the last test disturbs the record
        parts = [F(1, d * d)] * d  # squared norms of T_1 P_b psi, all parallel to psi
        assert d**2 * parts[0] - sum(parts) == 1 - F(1, d)
    return largest


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    rng = Random(20270102)
    print(
        "outcome lists in exact arithmetic:", arithmetic(rng), "(66 attained, 65 fails)"
    )
    print(f"strings of measurements, largest value / bound: {strings(rng):.3f}")
    worst = 0.0
    for d, K in (
        ((2,), 2),
        ((3,), 2),
        ((2, 2), 2),
        ((2, 3), 2),
        ((3, 2), 3),
        ((2, 2, 2), 2),
    ):
        for _ in range(6):
            found, bound = experiment(d, K, rng)
            assert found <= bound
            worst = max(worst, found / bound)
    print(f"random experiments, largest violation / upper bound: {worst:.3f}")
    count = 0
    for d, K in (
        ((2,), 2),
        ((3,), 2),
        ((9,), 3),
        ((2, 2), 2),
        ((3, 3), 2),
        ((2, 3), 4),
        ((2, 2, 3), 2),
        ((3, 2, 3), 2),
        ((2, 4, 3), 2),
        ((2, 2, 5), 2),
        ((2, 2, 3), 7),
    ):
        for j in range(len(d)):
            for second in (False, True)[: 1 + (j < len(d) - 1)]:
                for eps in (1e-6, 0.03, 1.0):
                    example(d, K, j, eps, second, rng)
                    count += 1
    print("examples of the lower bound, built and tested:", count)
    found = example((10, 1000), 2, 1, 1e-3, False, rng, grid=24)
    bound = explicit((10, 1000), 2, (1e-6, 1e-8), ([], []))[2]
    print(
        f"10 and 1000 answers, then yes or no: bound {bound:.4f}, example {found:.3f}"
    )
    assert bound < 0.028 and found > 0.09
    print("records that do not commute, error zero: violation", conditions())
