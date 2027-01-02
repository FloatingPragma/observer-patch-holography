"""Checks for README.md and PROOFS.md. Standard library only.

Run python3 -IBS check.py. Part 1 is exact rational arithmetic. Parts 2 and 3 use 72 decimal digits.
The unit of length is the radius R = 1. The proofs do not depend on this program.
"""

from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import product
from math import ceil, cos, floor, log, pi, sqrt
from random import Random

getcontext().prec = 72


# Part 1. Identities and weights in exact arithmetic.

def mul(p, q):
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def power(p, n):
    out = [Q(1)]
    for _ in range(n):
        out = mul(out, p)
    return out


def integral(p):
    return sum(c / (i + 1) for i, c in enumerate(p))


def plus(*terms):
    """Sum of polynomials with coefficients: plus((c1, p1), (c2, p2), ...)."""
    out = [Q(0)] * max(len(p) for _, p in terms)
    for c, p in terms:
        for i, a in enumerate(p):
            out[i] += c * a
    return out


def conformal():
    """r + i tau = tanh((rho + i theta)/2), Omega = 1/(y + c) with y = cosh(rho), c = cos(theta).

    The last two identities are polynomials of degree two in y, in c and in d, so these points prove them."""
    for d, p, h in product(range(1, 9), (Q(2), Q(3), Q(5), Q(7, 2)), (Q(1, 2), Q(1, 3), Q(-2), Q(3))):
        y, c, sh, sn = (p + 1 / p) / 2, (1 - h * h) / (1 + h * h), (p - 1 / p) / 2, 2 * h / (1 + h * h)
        u, a = y + c, Q(d - 1, 2)
        x, z = p * c, p * sn                                              # exp(rho + i theta) = x + i z
        norm = (x + 1) ** 2 + z * z
        assert ((x * x - 1 + z * z) / norm, 2 * z / norm) == (sh / u, sn / u)     # r = Omega sinh, tau = Omega sin
        assert (1 + y * c) ** 2 + (y * y - 1) * (1 - c * c) == u ** 2     # dr^2 + dtau^2 = Omega^2 (...)
        # (d/dtheta)^2 u^-a + Laplacian u^-a = -a^2 u^-a, multiplied by u^(a+2)
        circle = a * c * u + a * (a + 1) * (1 - c * c)
        space = a * (a + 1) * (y * y - 1) - d * a * y * u
        assert circle + space == -a * a * u * u


def dirichlet(dims, wrong=Q(0)):
    """L[beta^a f] = int (beta |grad f|^2 + (d-1)/2 f^2) for f = beta^k r^l Y_l. Returns the number of cases."""
    beta, r2, cases = [Q(1, 2), Q(0), Q(-1, 2)], [Q(0), Q(0), Q(1)], 0
    for d, k, l in product(dims, (1, 2, 3), (0, 1, 2)):
        if d == 1 and l > 1:
            continue
        a, ang = Q(d - 1, 2), l * (l + d - 2)
        half = lambda m: plus((l, beta), (-m, r2))                        # r beta^(1-m) d/dr (beta^m r^l) / r^l
        left = plus((1, mul(power(beta, 2 * k - 1), power(half(a + k), 2))), (ang, power(beta, 2 * k + 1)),
                    (-a * a, mul(power(beta, 2 * k - 1), r2)))
        right = plus((1, mul(power(beta, 2 * k - 1), power(half(Q(k)), 2))), (ang, power(beta, 2 * k + 1)),
                     (a + wrong, mul(power(beta, 2 * k), r2)))
        assert l > 0 or left[0] == right[0] == 0
        weigh = lambda p: sum(c / (i + 2 * l + d - 2) for i, c in enumerate(p) if c)      # times r^(2l + d - 3)
        assert weigh(left) == weigh(right)
        cases += 1
    return cases


def weights():
    """w = 1/M_1 with M_k = sum over n of coefficient * r^(2n). Closed forms and the chain of inequalities."""
    terms = 60
    for d in range(1, 13):
        mean = [Q(1)]                                                     # average of (e.x/r)^(2n)
        for n in range(terms):
            mean.append(mean[-1] * Q(2 * n + 1, 2 * n + d))
        m1, m3 = mean, [(n + 1) * (2 * n + 1) * a for n, a in enumerate(mean)]
        if d == 1:                                                        # M_1 = 1/(1-s), M_3 = (1+3s)/(1-s)^3, s = r^2
            assert all(a == 1 for a in m1)
            assert mul([Q(1), Q(3)], [Q((n + 1) * (n + 2), 2) for n in range(terms)])[:terms] == m3[:terms]
        if d == 2:                                                        # M_1^2 = 1/(1-s), (2 M_3)^2 = (2+s)^2/(1-s)^5
            assert mul(m1, m1)[:terms] == [1] * terms
            square = mul(mul(m3, m3)[:terms], power([Q(1), Q(-1)], 5))[:terms]
            assert [4 * a for a in square] == [4, 4, 1] + [0] * (terms - 3)
        if d == 3:                                                        # 1/M_1 = 2r/ln((1+r)/(1-r)), M_3 = 1/(1-s)^2
            assert m1 == [Q(1, 2 * n + 1) for n in range(terms + 1)]
            assert m3 == [Q(n + 1) for n in range(terms + 1)]
        for k in range(1, 20):
            r = Q(k, 20)
            low = sum(a * r ** (2 * n) for n, a in enumerate(m1))
            high = low + r ** (2 * terms + 2) / (1 - r * r)               # all coefficients are at most one
            assert low >= 1 and 1 / low <= 1                              # w <= 1
            assert 1 / high >= 1 - r                                      # w >= 1 - r
            assert 1 / high >= (1 - r * r) / 2                            # w >= beta


def weight_c():
    """c = average over e of (1 - x.e) |grad(w / (1 - x.e))|^2 by quadrature, against the closed forms."""
    def closed(d, r):
        s = 1 - r * r
        if d == 1:
            return s, 1.0
        if d == 2:
            return sqrt(s), (2 - r * r) / (2 * s ** 1.5)
        q = log((1 + r) / (1 - r))
        w = 2 * r / q
        slope = 2 / q - 4 * r / (q * q * s)
        return w, w * w / s ** 2 - slope ** 2 / w

    n, rules = 400, {1: [(1.0, .5), (-1.0, .5)]}                          # pairs (cosine of the angle, weight)
    rules[2] = [(cos(2 * pi * i / n), 1 / n) for i in range(n)]
    rules[3] = [(-1 + 2 * i / n, (1 if i in (0, n) else 4 if i % 2 else 2) / (3 * n)) for i in range(n + 1)]
    worst = 0.0
    for d, k in product((1, 2, 3), range(1, 9)):
        r = k / 10
        m1 = sum(a / (1 - r * u) for u, a in rules[d])
        w, ratio = 1 / m1, -sum(a * u / (1 - r * u) ** 2 for u, a in rules[d]) / m1          # ratio = w'/w
        c = sum(a * w * w / (1 - r * u) * (ratio ** 2 + 2 * ratio * u / (1 - r * u) + 1 / (1 - r * u) ** 2)
                for u, a in rules[d])
        exact = closed(d, r)
        worst = max(worst, abs(w / exact[0] - 1), abs(c / exact[1] - 1))
    assert worst < 1e-6
    return worst


# Part 2. Ordered products: forms a, b of finitely many oscillators (Proposition 14).

def arctan_inverse(n):
    term = total = D(1) / n
    k = 1
    while abs(term) > D(10) ** -80:
        term, k = -term / (n * n), k + 2
        total += term / k
    return total


PI = 4 * (4 * arctan_inverse(5) - arctan_inverse(239))


def matmul(a, b):
    b = list(zip(*b))
    return [[sum(x * y for x, y in zip(r, c)) for c in b] for r in a]


def transpose(a):
    return [list(r) for r in zip(*a)]


def eye(n):
    return [[D(int(i == j)) for j in range(n)] for i in range(n)]


def add(*terms):
    """Linear combination of matrices: add((c1, A1), (c2, A2), ...)."""
    return [[sum(c * m[i][j] for c, m in terms) for j in range(len(terms[0][1]))] for i in range(len(terms[0][1]))]


def symmetric(a):
    return add((D("0.5"), a), (D("0.5"), transpose(a)))


def eigen(a):
    """Jacobi rotations. Returns the eigenvalues and the list of eigenvectors."""
    n, a, v = len(a), [list(r) for r in a], eye(len(a))
    size = max(abs(x) for r in a for x in r)
    tiny = size * D(10) ** -66
    for _ in range(80):
        if all(abs(a[i][j]) < tiny for i in range(n) for j in range(i)):
            return [a[i][i] for i in range(n)], v
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < tiny:
                    continue
                h = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if h >= 0 else -1) / (abs(h) + (h * h + 1).sqrt())
                c = 1 / (t * t + 1).sqrt()
                s = t * c
                x = [c * g - s * k for g, k in zip(a[p], a[q])]
                y = [s * g + c * k for g, k in zip(a[p], a[q])]
                x[p], x[q], y[p], y[q] = c * x[p] - s * x[q], D(0), D(0), s * y[p] + c * y[q]
                a[p], a[q] = x, y
                for i in range(n):
                    if i != p and i != q:
                        a[i][p], a[i][q] = x[i], y[i]
                v[p], v[q] = [c * g - s * k for g, k in zip(v[p], v[q])], [s * g + c * k for g, k in zip(v[p], v[q])]
    raise AssertionError("no convergence")


def lowest(a):
    return min(eigen(symmetric(a))[0])


def function(a, f):
    values, v = eigen(a)
    return [[sum(f(x) * u[i] * u[j] for x, u in zip(values, v)) for j in range(len(a))] for i in range(len(a))]


def inverse(a):
    n = len(a)
    m = [list(r) + e for r, e in zip(a, eye(n))]
    for i in range(n):
        p = max(range(i, n), key=lambda k: abs(m[k][i]))
        m[i], m[p] = m[p], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for k in range(n):
            if k != i:
                m[k] = [x - m[k][i] * y for x, y in zip(m[k], m[i])]
    return [r[n:] for r in m]


def cholesky(a):
    n, l = len(a), [[D(0)] * len(a) for _ in a]
    for i in range(n):
        for j in range(i + 1):
            s = a[i][j] - sum(l[i][k] * l[j][k] for k in range(j))
            l[i][j] = s.sqrt() if i == j else s / l[j][j]
    return l


def artanh(x):
    return ((1 + x) / (1 - x)).ln() / 2


def parts(steps):
    """steps = [(length, W), ...] from theta = pi down to theta = 0.

    Returns the matrices E and N with b(q, F(Z)q) = q.Eq and b(jp, G(Z)jp) = p.Np."""
    n = len(steps[0][1])
    c, dc, s, ds = eye(n), add((0, eye(n))), add((0, eye(n))), eye(n)     # solutions of x'' = W x from the middle
    for t, w in steps:
        ch = function(w, lambda x: ((t * x.sqrt()).exp() + (-t * x.sqrt()).exp()) / 2)
        sh = function(w, lambda x: ((t * x.sqrt()).exp() - (-t * x.sqrt()).exp()) / 2 / x.sqrt())
        wsh = matmul(w, sh)
        c, dc = add((1, matmul(ch, c)), (1, matmul(sh, dc))), add((1, matmul(wsh, c)), (1, matmul(ch, dc)))
        s, ds = add((1, matmul(ch, s)), (1, matmul(sh, ds))), add((1, matmul(wsh, s)), (1, matmul(ch, ds)))
    a, b = symmetric(matmul(dc, inverse(c))), symmetric(matmul(ds, inverse(s)))
    l = cholesky(b)
    li = inverse(l)
    z, v = eigen(symmetric(matmul(matmul(li, a), transpose(li))))
    up, down = matmul(v, transpose(l)), matmul(v, li)                     # rows: L u and L^-T u for eigenvectors u
    roots = [x.sqrt() for x in z]
    fill = lambda rows, f: [[sum(f(x) * r[i] * r[j] for x, r in zip(roots, rows)) for j in range(n)] for i in range(n)]
    return fill(up, lambda x: x * artanh(x)), fill(down, lambda x: artanh(x) / x)


def ordered(rng, trials):
    """Random symmetric functions W that do not decrease on [0, pi]. Smallest eigenvalues of E/pi - W_0, N/pi - 1."""
    worst = [D(9), D(9)]
    for trial in range(trials):
        n = 1 + trial % 3

        def positive(rank, scale):
            g = [[D(repr(rng.gauss(0, 1))) for _ in range(rank)] for _ in range(n)]
            return [[D(repr(scale)) * sum(x * y for x, y in zip(p, q)) for q in g] for p in g]

        w = add((1, positive(n, 10 ** rng.uniform(-1, .5))), (D("0.01"), eye(n)))
        cuts = [D(0)] + sorted(D(repr(rng.random())) for _ in range(rng.choice((1, 2, 3)))) + [D(1)]
        first, steps = w, []
        for lo, hi in zip(cuts, cuts[1:]):
            steps.append((PI * (hi - lo), w))
            w = add((1, w), (1, positive(1, 10 ** rng.uniform(-1, 1))))
        e, m = parts(steps[::-1])
        worst[0] = min(worst[0], lowest(add((1 / PI, e), (-1, first))))
        worst[1] = min(worst[1], lowest(add((1 / PI, m), (-1, eye(n)))))
    return worst


# Part 3. A lattice field in a ball of three dimensions, rotation invariant data.

def chain(n, size, mass2):
    """omega and 1/omega for an oscillator chain with fixed ends, restricted to the first n sites."""
    x = PI / (size + 1)
    term, cosine, k = D(1), D(1), 0
    while abs(term) > D(10) ** -80:
        k += 2
        term = -term * x * x / (k * (k - 1))
        cosine += term
    sin, cos = [D(0), (1 - cosine * cosine).sqrt()], [D(1), cosine]
    while len(sin) < 2 * (size + 1):
        sin.append(2 * cosine * sin[-1] - sin[-2])
        cos.append(2 * cosine * cos[-1] - cos[-2])
    up, down = [[D(0)] * n for _ in range(n)], [[D(0)] * n for _ in range(n)]
    for k in range(1, size + 1):
        w = (mass2 + 2 - 2 * cos[k]).sqrt()
        v = [sin[j * k % (2 * size + 2)] for j in range(1, n + 1)]
        for i in range(n):
            p, q = 2 * v[i] * w / (size + 1), 2 * v[i] / w / (size + 1)
            for j in range(i + 1):
                up[i][j] += p * v[j]
                down[i][j] += q * v[j]
    for i in range(n):
        for j in range(i):
            up[j][i], down[j][i] = up[i][j], down[i][j]
    return up, down


def packet(n, mass):
    """Entropies S(0, g) and S(f, 0) divided by pi, for r g = r f = r (1 - r^2)^3 and lattice spacing 1/(n + 1/2)."""
    h = 1 / (n + D("0.5"))
    up, down = chain(n, 40 * n if mass == 0 else 8 * n if mass < 2 else 4 * n, (mass * h) ** 2)
    l = cholesky(up)
    lt = transpose(l)
    values, v = eigen(symmetric(matmul(matmul(lt, down), l)))             # 1/z for the eigenvalues z of Z
    data = [(j * h) * (1 - (j * h) ** 2) ** 3 for j in range(1, n + 1)]
    low = []
    for i in range(n):
        low.append((data[i] - sum(l[i][k] * low[k] for k in range(i))) / l[i][i])
    high = [sum(x * y for x, y in zip(r, data)) for r in lt]
    g = f = D(0)
    for x, u in zip(values, v):
        t = 1 / x.sqrt()
        g += artanh(t) / t * sum(x * y for x, y in zip(low, u)) ** 2
        f += artanh(t) * t * sum(x * y for x, y in zip(high, u)) ** 2
    return g * h * h / PI, f / PI


def packets():
    """Ratios S/Q for masses 0, 1, 2, 4, 8 in units 1/R. Q and the integral of f^2 are exact."""
    beta, base = [Q(1, 2), Q(0), Q(-1, 2)], [Q(1), Q(0), Q(-1)]
    data = mul([Q(0), Q(1)], power(base, 3))
    slope = [i * c for i, c in enumerate(data)][1:]
    qg, qf, square = (integral(mul(beta, mul(data, data))), integral(mul(beta, mul(slope, slope))),
                      integral(mul(data, data)))
    sizes = (8, 12, 16)
    steps = [Q(4, (2 * n + 1) ** 2) for n in sizes]                       # squares of the lattice spacing
    out = []
    for mass in (0, 1, 2, 4, 8):
        runs = [packet(n, mass) for n in sizes]
        ratios = []
        for part, q in ((0, qg), (1, qf + mass * mass * qg)):
            total = 0.0                                                   # extrapolation to spacing zero
            for i in range(3):
                weight = Q(1)
                for j in range(3):
                    if j != i:
                        weight *= steps[j] / (steps[j] - steps[i])
                total += float(weight) * float(runs[i][part]) / float(q)
            ratios.append(total)
        out.append((mass, ratios[0], ratios[1], 2 + float(square / (qf + mass * mass * qg))))
    return out


def below(rows, factor):
    assert all(g < factor for _, g, _, _ in rows)


def fails(claim, *args):
    try:
        claim(*args)
    except AssertionError:
        return True
    return False


def main():
    conformal()
    cases = dirichlet(range(1, 8))
    assert all(fails(dirichlet, (d,), Q(1, 100)) for d in range(1, 8))
    weights()
    error = weight_c()
    print(f"1. Exact: conformal factor in d = 1..8, {cases} Dirichlet integrals, closed forms of w for d = 1, 2, 3,")
    print("   max(R - r, beta) <= w <= R for d = 1..12. The constant (d-1)/2 raised by 1/100 fails for d = 1..7.")
    print(f"   Weight c for d = 1, 2, 3: quadrature and closed forms differ by at most {error:.0e} (relative).")
    unit = 1 / D("0.1973269804")                                          # 1 micrometre * 1 eV / (hbar c)
    low, top = PI * (1 - D("0.5") ** 2) * unit, 2 * PI * unit
    print(f"   Energy 1 eV in the inner half of a ball of radius 1 micrometre: {floor(low * 10) / 10} <= S <= {ceil(top * 10) / 10}.")

    e, m = ordered(Random(2), 60)
    assert e > 0 and m > 0
    print("2. Ordered products: 60 random monotone W, smallest excess over the bounds "
          f"{float(e):.1e} and {float(m):.1e}.")
    one = lambda x: [[D(x)]]
    e, m = parts([(PI * 11 / 14, one(1)), (PI / 7, one(30)), (PI / 14, one(1))])
    assert m[0][0] < PI - D("0.9")
    print(f"   Control: W >= W_0 without monotonicity gives {float(m[0][0]):.4f}, the bound would be {float(PI):.4f}.")
    w0, bump = [[D(5), D(-7)], [D(-7), D(10)]], [[D(1), D(0)], [D(0), D(0)]]
    steps = lambda x: [(D("0.5"), add((1, w0), (x, bump))), (D("0.2"), w0)]
    gap = lowest(add((1, parts(steps(100))[1]), (-1, parts(steps(50))[1])))
    assert gap < D("-0.003")
    print(f"   Two oscillators: a larger W in the middle lowers the momentum part by up to {float(-gap):.4f}.")

    rows = packets()
    print("3. Packet r f = r g = r (1 - r^2)^3 in three dimensions, lattice values extrapolated.")
    print("   mR    S(0,g)/Q    S(f,0)/Q    upper bound/Q for (0,g) and (f,0)")
    for mass, g, f, top in rows:
        print(f"   {mass}     {g:.4f}      {f:.4f}      2.0000  {top:.4f}")
        if mass == 0:
            assert abs(g - 1) < 1e-3 and abs(f - 1) < 1e-3                # exact massless entropy
        else:
            assert 1 < g < 2 and 1 < f < top
    below(rows, 2)
    assert fails(below, rows, 1.4)
    print("   Control: the factor 2 of Corollary 3 replaced by 1.4 fails.")


if __name__ == "__main__":
    main()
