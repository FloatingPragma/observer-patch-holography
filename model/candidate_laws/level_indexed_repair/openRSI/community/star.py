"""Exact tests of the star theorems in STAR.md. Run with python3 -IBS star.py."""

from fractions import Fraction as F
from itertools import combinations, product
from math import exp, log, prod, sqrt
from random import Random

RNG = Random(20270102)
FAIL = "failure"


def words(n):
    return list(product((0, 1), repeat=n))


def signs(n):
    return list(product((1, -1), repeat=n))


def chi(t, x):
    return (-1) ** sum(a * b for a, b in zip(t, x))


def tensor(factors, t):
    return prod(f[s] for f, s in zip(factors, t))


def loads(h, n):
    """The functions L and M of a family of Fourier coefficients h[b][t]."""
    return ({t: sum(abs(v[t]) for v in h.values()) for t in words(n)},
            {t: sum(v[t] for v in h.values()) for t in words(n)})


def per_label(mass, h):
    """Condition (b)."""
    return all(sum(map(abs, h[b].values())) <= mass[b] for b in mass)


def model(n, mass, h, p, A=None):
    """Theorem 1: source laws and relay rule. Returns None if a probability is negative."""
    A = A or [(F(0), F(0))] * n
    L, M = loads(h, n)
    assert all(M[t] == tensor(A, t) for t in words(n))
    d = {b: mass[b] - sum(map(abs, h[b].values())) for b in mass}
    e = {t: tensor(p, t) - L[t] for t in words(n)}
    D = sum(e.values())
    if min(d.values()) < 0 or min(e.values()) < 0:
        return None
    assert D == sum(d.values())
    joint = {}
    for r, t in product(signs(n), words(n)):
        source = [(p[i][t[i]] + r[i] * A[i][t[i]]) / 2 for i in range(n)]
        assert min(source) >= 0
        weight, sign = prod(source), prod(r)
        total = tensor(p, t) + sign * M[t]
        if not weight:
            continue
        rule = {b: (abs(h[b][t]) + (d[b] * e[t] / D if D else 0) + sign * h[b][t]) / total
                for b in mass}
        assert min(rule.values()) >= 0 and sum(rule.values()) == 1
        joint[r, t] = {b: weight * q for b, q in rule.items()}
    return joint


def observe(n, joint):
    """The complete table P(a, b | x) recorded with the answers r (-1)^(t x)."""
    table = {}
    for (r, t), row in joint.items():
        for x in words(n):
            a = tuple(r[i] * (-1) ** (t[i] * x[i]) for i in range(n))
            for b, w in row.items():
                table[x, a, b] = table.get((x, a, b), 0) + w
    return table


def unbiased(n, mass, h):
    """The complete unbiased table with these full correlations."""
    table = {}
    for x, a, b in product(words(n), signs(n), mass):
        E = sum(chi(t, x) * h[b][t] for t in words(n))
        table[x, a, b] = (mass[b] + prod(a) * E) / 2**n
    assert min(table.values()) >= 0
    return table


def same(u, v):
    return all(u.get(k, 0) == v.get(k, 0) for k in set(u) | set(v))


def full(n, table, labels):
    """P(b) and the Fourier coefficients read from a complete table."""
    zero = (0,) * n
    mass = {b: sum(table.get((zero, a, b), 0) for a in signs(n)) for b in labels}
    h = {b: {t: sum(chi(t, x) * prod(a) * table.get((x, a, b), 0)
                    for x in words(n) for a in signs(n)) / F(2**n) for t in words(n)}
         for b in labels}
    return mass, h


def lossy(n, mass, h, eta):
    """Success at rate eta. The failure is a separate label without information."""
    M = loads(h, n)[1]
    return ({b: eta * m for b, m in mass.items()} | {FAIL: 1 - eta},
            {b: {t: eta * v for t, v in h[b].items()} for b in h}
            | {FAIL: {t: (1 - eta) * v for t, v in M.items()}})


def entropy(weights):
    return -sum(w * log(w) for w in weights if w)


def certified_rate(n, L, p, nu):
    """Exact value of eta_0 from a product law p and a law nu with the marginals p."""
    assert sum(nu.values()) == 1 and min(nu.values()) >= 0
    for i, s in product(range(n), (0, 1)):
        assert sum(w for t, w in nu.items() if t[i] == s) == p[i][s]
    ratio = {t: tensor(p, t) / L[t] for t in words(n) if L[t]}
    rate = min(ratio.values())
    assert all(ratio[t] == rate for t, w in nu.items() if w)
    T = sum(map(entropy, p)) - entropy(nu.values())           # the second expression
    D = sum(w * log(w / L[t]) for t, w in nu.items() if w)
    assert abs(exp(D - T) - rate) < 1e-12
    return rate


def below_product(a, b):
    """sqrt(a) + sqrt(b) <= 1 in exact arithmetic."""
    return a + b <= 1 and 4 * a * b <= (1 - a - b) ** 2


def rand(lo, hi, den=60):
    return F(RNG.randint(lo * den, hi * den), den)


def part_criterion():
    """Theorem 1 on random biased data, in both directions."""
    built = 0
    while built < 12:
        n, labels = RNG.choice((2, 3)), range(3)
        p = [(q, 1 - q) for q in (F(RNG.randint(1, 9), 10) for _ in range(n))]
        A = [tuple(q * rand(-1, 1) for q in pair) for pair in p]
        share = {t: [rand(0, 1) for _ in range(2)] for t in words(n)}
        h = {b: {} for b in labels}
        for t in words(n):
            m, room = tensor(A, t), (tensor(p, t) - abs(tensor(A, t))) / 4
            u, v = (room * z for z in share[t])
            h[0][t], h[1][t], h[2][t] = m + u, v, -u - v
        used = {b: sum(map(abs, h[b].values())) for b in labels}
        mass = {b: used[b] + (1 - sum(used.values())) / 3 for b in labels}
        table = observe(n, model(n, mass, h, p, A))
        assert full(n, table, labels) == (mass, h)
        built += 1
    for _ in range(12):
        n = RNG.choice((2, 3))
        source = []
        for _ in range(n):
            w = [RNG.randint(0, 5) for _ in range(4)]
            w[RNG.randrange(4)] += 1
            source.append({k: F(v, sum(w)) for k, v in zip(product((1, -1), (0, 1)), w)})
        joint = {}
        for keys in product(source[0], repeat=n):
            r, t = zip(*keys)
            w = [RNG.choice((0, 0, 1, 4)) for _ in range(3)]
            w[RNG.randrange(3)] += 1
            weight = prod(source[i][keys[i]] for i in range(n))
            joint[r, t] = {b: weight * F(w[b], sum(w)) for b in range(3)}
        mass, h = full(n, observe(n, joint), range(3))
        L, M = loads(h, n)
        p = [[sum(v for (r, t), v in s.items() if t == k) for k in (0, 1)] for s in source]
        A = [[sum(r * v for (r, t), v in s.items() if t == k) for k in (0, 1)] for s in source]
        assert all(M[t] == tensor(A, t) and L[t] <= tensor(p, t) for t in words(n))
        assert per_label(mass, h)
    print("Theorem 1: 12 biased tables rebuilt exactly, 12 random models satisfy (a), (b), (c)")


def part_four_sources():
    """The worked example with its threshold, the full table and the control above it."""
    n, half = 4, [(F(1, 2), F(1, 2))] * 4
    ends = ((0,) * n, (1,) * n)
    mass = {b: F(1, 4) for b in product((1, -1), repeat=2)}
    h = {b: {t: F(0) for t in words(n)} | {ends[0]: F(b[0], 16), ends[1]: F(b[1], 16)}
         for b in mass}
    L, M = loads(h, n)
    assert not any(M.values()) and per_label(mass, h)
    assert certified_rate(n, L, half, {t: F(1, 2) for t in ends}) == F(1, 4)
    noisy = {t: F(2, 3) * v for t, v in L.items()}
    assert certified_rate(n, noisy, half, {t: F(1, 2) for t in ends}) == F(3, 8)
    for eta, works in ((F(1, 5), True), (F(1, 4), True), (F(251, 1000), False)):
        data = lossy(n, mass, h, eta)
        joint = model(n, *data, half)
        assert (joint is not None) == works
        if works:
            table = unbiased(n, *data)
            assert len(table) == 1280 and same(observe(n, joint), table)
    print("Four sources: the table of 1,280 entries has a model at 1/4, control at 0.251 rejected")


def part_rates():
    """The entropy formula: exact certificates, weak duality and the general lower bound."""
    for n in range(2, 7):                                     # the equality case of Theorem 3
        ends = ((0,) * n, (1,) * n)
        L = {t: F(t in ends, 2) for t in words(n)}
        rate = certified_rate(n, L, [(F(1, 2), F(1, 2))] * n, {t: F(1, 2) for t in ends})
        assert rate == F(1, 2 ** (n - 1))
    L = dict(zip(words(2), (F(k, 325) for k in (192, 108, 0, 15))))      # BILOCAL.md
    nu = dict(zip(words(2), (F(16, 25), F(244, 1025), F(0), F(5, 41))))
    p = [(F(36, 41), F(5, 41)), (F(16, 25), F(9, 25))]
    assert certified_rate(2, L, p, nu) == F(39, 41)
    for _ in range(300):
        n = RNG.randint(2, 5)
        w = [RNG.random() ** 4 for _ in words(n)]
        L = {t: v / sum(w) for t, v in zip(words(n), w)}
        side = [[sum(v for t, v in L.items() if t[i] == s) ** (1 / n) for s in (0, 1)]
                for i in range(n)]
        q = [[v / sum(pair) for v in pair] for pair in side]
        floor = min(tensor(q, t) / L[t] for t in L)
        assert floor >= 2.0 ** (1 - n) - 1e-12
        w = [RNG.random() ** 3 for _ in words(n)]
        nu = {t: v / sum(w) for t, v in zip(words(n), w)}
        m = [[sum(v for t, v in nu.items() if t[i] == s) for s in (0, 1)] for i in range(n)]
        bound = exp(sum(v * log(v / L[t]) for t, v in nu.items())
                    - sum(v * log(v / tensor(m, t)) for t, v in nu.items()))
        assert floor <= bound + 1e-12
    print("Entropy formula: 2^(1-n) for n = 2 to 6 and 39/41 certified, 300 random bounds hold")


def part_independence():
    """Control: (a) does not replace M = 0 in Theorem 2."""
    mass, one = {0: F(1)}, (F(1), F(0))
    h = {0: {t: F(t == (0, 0)) for t in words(2)}}
    coin = unbiased(2, mass, h)
    L, M = loads(h, 2)
    assert per_label(mass, h) and all(L[t] <= tensor([one, one], t) for t in L)
    assert M == {t: tensor([one, one], t) for t in M} and any(M.values())
    joint = observe(2, model(2, mass, h, [one, one], [one, one]))
    assert full(2, joint, [0]) == (mass, h) and not same(joint, coin)
    zero = (0, 0)
    table = [[coin[zero, (a, c), 0] for c in (1, -1)] for a in (1, -1)]
    assert table[0][0] * table[1][1] != table[0][1] * table[1][0]
    print("Shared coin: unbiased with (a), (b), (c), yet the outer signs are dependent (control)")


def part_replaced():
    """Two biased sources: the failure label kept, or replaced by a random outcome."""
    def entries(eta, kept):
        h = {(b, c): (F(3, 16) * (b + F(1, 2)), F(c, 32)) for b in (1, -1) for c in (1, -1)}
        M = [sum(v[k] for v in h.values()) for k in (0, 1)]
        if kept:
            return [eta * sum(abs(v[k]) for v in h.values()) + (1 - eta) * abs(M[k])
                    for k in (0, 1)]
        return [sum(abs(eta * v[k] + (1 - eta) * M[k] / 4) for v in h.values()) for k in (0, 1)]
    assert below_product(*entries(F(1, 2), True))
    assert not below_product(*entries(F(501, 1000), True))
    assert below_product(*entries(F(67, 100), False))
    assert not below_product(*entries(F(68, 100), False))
    print("Biased outcomes: critical rate 1/2 with the failure kept, 0.672 with it replaced")


def effects(a, d=F(1)):
    """A sign observable d (cos Z + sin X) with a rational angle."""
    s, c = 2 * a / (1 + a * a), (1 - a * a) / (1 + a * a)
    return [[d * c, d * s], [d * s, -d * c]]


def halves(rho, obs):
    """sigma_0 and sigma_1 of Lemma 1 for a two-qubit density matrix and two observables."""
    out = []
    for s in (1, -1):
        O = [[(obs[0][i][j] + s * obs[1][i][j]) / 2 for j in (0, 1)] for i in (0, 1)]
        out.append([[sum(O[j][i] * rho[2 * i + k][2 * j + m] for i in (0, 1) for j in (0, 1))
                     for m in (0, 1)] for k in (0, 1)])
    return out


def squares(sigma):
    """u^2 + v^2 for a real symmetric 2 by 2 matrix, without square roots."""
    (a, b), (_, d) = sigma
    return a * a + 2 * b * b + d * d + 2 * max(a * d - b * b, 0)


def random_state(base=(0, 0, 0, 0), size=4):
    """A density matrix with integer vectors base + noise, mixed in a third of the cases."""
    rho = [[F(0)] * 4 for _ in range(4)]
    for _ in range(RNG.choice((1, 1, 2))):
        v = [x + RNG.randint(-size, size) for x in base]
        v[0] += not any(v)
        rho = [[rho[i][j] + v[i] * v[j] for j in range(4)] for i in range(4)]
    trace = sum(rho[i][i] for i in range(4))
    return [[x / trace for x in row] for row in rho]


def random_effects():
    """The projectors of a joint measurement: the Bell basis after up to two reflections."""
    basis = [[F(x) for x in v] for v in
             ((1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0))]
    for _ in range(RNG.randint(0, 2)):
        w = [RNG.randint(-3, 3) for _ in range(4)]
        w[0] += not any(w)
        norm = sum(x * x for x in w)
        basis = [[x - 2 * y * sum(p * q for p, q in zip(v, w)) / norm for x, y in zip(v, w)]
                 for v in basis]
    return [[[x * y / 2 for y in v] for x in v] for v in basis]


def dominated(m):
    """Is the 2 by 2 array below a product distribution? The finite check of BILOCAL.md."""
    cuts = {F(0), F(1)} | {m[0][u] / (m[0][u] + m[1][u]) for u in (0, 1) if m[0][u] + m[1][u]}
    cuts = sorted(cuts)
    for y in cuts:
        w = (y, 1 - y)
        if any(m[t][u] and not w[t] for t in (0, 1) for u in (0, 1)):
            continue
        if sum(max(m[t][u] / w[t] for t in (0, 1) if w[t]) for u in (0, 1)) <= 1:
            return True
    for lo, hi in zip(cuts, cuts[1:]):
        y, a, b = (lo + hi) / 2, F(0), F(0)
        for u in (0, 1):
            if m[0][u] * (1 - y) >= m[1][u] * y:
                a += m[0][u]
            else:
                b += m[1][u]
        if a * (1 - lo) ** 2 >= b * lo**2 and a * (1 - hi) ** 2 <= b * hi**2:
            if below_product(a, b):
                return True
    return False


def part_quantum():
    """Lemmas 1 and 2, Theorem 4 for two sources, and controls with larger constants."""
    for _ in range(400):
        obs = [effects(rand(-3, 3, 7), F(RNG.randint(1, 4), 4)) for _ in (0, 1)]
        assert below_product(*map(squares, halves(random_state(), obs)))
    for _ in range(400):
        n, pairs = RNG.choice((2, 4, 6)), []
        for _ in range(n):
            a = F(RNG.randint(0, 20), 20)
            pairs.append((2 * a / (1 + a * a), (1 - a * a) / (1 + a * a)))
        c = F(1, 2 ** (n // 2))
        assert c * prod(u + v for u, v in pairs) + (1 - c) * prod(abs(u - v) for u, v in pairs) <= 1
    u, v, c = F(20, 29), F(21, 29), F(51, 100)                 # control: constant above 1/2
    assert c * (u + v) ** 2 + (1 - c) * (u - v) ** 2 > 1
    beaten = 0
    for _ in range(300):
        angle = lambda: rand(1, 2, 5) / 4
        pair = [halves(random_state((6, 0, 0, RNG.randint(1, 6)), 1), [effects(a), effects(-a)])
                for a in (angle(), angle())]
        joint = random_effects()
        assert all(sum(B[i][j] for B in joint) == (i == j) for i in range(4) for j in range(4))
        h = [[[sum(B[2 * i + k][2 * j + m] * pair[0][t][j][i] * pair[1][s][m][k]
                   for i, j, k, m in product((0, 1), repeat=4)) for s in (0, 1)] for t in (0, 1)]
             for B in joint]
        L, M = ([[sum(f(g[t][s]) for g in h) for s in (0, 1)] for t in (0, 1)]
                for f in (abs, lambda z: z))
        assert M[0][0] * M[1][1] == M[0][1] * M[1][0]
        mix = lambda eta: [[eta * L[t][s] + (1 - eta) * abs(M[t][s]) for s in (0, 1)]
                           for t in (0, 1)]
        assert dominated(mix(F(1, 2)))
        beaten += not dominated(mix(F(1)))
    ideal = [[F(20, 29) ** 2, F(0)], [F(0), F(21, 29) ** 2]]     # control: optimal constant
    assert dominated([[x / 2 for x in row] for row in ideal])
    assert not dominated([[x * F(501, 1000) for x in row] for row in ideal])
    assert beaten
    print(f"Quantum sources: 300 two-source networks pass at 1/2, {beaten} of them fail at 1,"
          " control at 0.501 rejected")


def part_optimal():
    """The commuting products used for optimality. Condition (b) fails for three sources."""
    for n in range(2, 12):
        if n % 2 == 0:
            J = [(0,) * n, (1,) * n]
        else:
            J = [(a, b) + (a ^ b,) * (n - 2) for a, b in product((0, 1), repeat=2)]
        gaps = [sum(a != b for a, b in zip(s, t)) for s, t in combinations(J, 2)]
        assert all(g and g % 2 == 0 for g in gaps)              # distinct and commuting
        assert all(2 * sum(t[i] for t in J) == len(J) for i in range(n))
        assert (len(J) ** 2 <= 2**n) == (n != 3)               # condition (b)
    print("Optimality: products commute for n = 2 to 11, (b) fails only at n = 3")


def part_three_sources():
    """The example with three sources. The rational c is just below (sqrt(3) - 1) / 2."""
    c, limit = F(183, 500), 8 * (3 + sqrt(3)) / 81
    size = {t: {0: c**3, 2: c * (1 - c * c)}.get(sum(t), F(0)) for t in words(3)}
    mass = {b: F(1, 8) for b in signs(3)}                      # signs of XXX, XZZ, ZXZ
    sign = lambda b: {(0, 0, 0): b[0], (0, 1, 1): b[1], (1, 0, 1): b[2], (1, 1, 0): -prod(b)}
    h = {b: {t: sign(b).get(t, 0) * size[t] / 8 for t in words(3)} for b in mass}
    L, M = loads(h, 3)
    assert L == size and not any(M.values()) and per_label(mass, h)
    assert 3 * F(367, 1000) - 2 * F(367, 1000) ** 3 > 1        # control: larger c breaks (b)
    third = [(F(1, 3), F(2, 3))] * 3
    rate = certified_rate(3, L, third, {t: F(1, 3) for t in words(3) if sum(t) == 2})
    assert rate == 4 / (27 * c * (1 - c * c)) and 0 < rate - limit < 1e-4
    data = lossy(3, mass, h, rate)
    assert same(observe(3, model(3, *data, third)), unbiased(3, *data))
    assert model(3, *lossy(3, mass, h, rate + F(1, 1000)), third) is None
    print(f"Three sources: local table with the critical rate {float(rate):.5f},"
          f" limit {limit:.5f}, control above it rejected")


def part_role():
    """Two classical correlated sources: the quantum constant 1/2 does not apply."""
    for k, q in product((F(1, 50), F(1, 4), F(3, 4)), (F(j, 40) for j in range(1, 41))):
        eta = q * q
        a = eta * (1 - k * k) + (1 - eta) * (1 - k) ** 2
        assert below_product(a, eta * k * k) == (2 - 2 * q - 2 * eta >= k * (1 - 3 * eta))
    k, q = F(1, 50), F(5, 8)
    assert not below_product(q * q * (1 - k * k) + (1 - q * q) * (1 - k) ** 2, (q * k) ** 2)
    print("Shared classical source: the same claim fails at the success rate 25/64 (control)")


def main():
    part_criterion()
    part_four_sources()
    part_rates()
    part_independence()
    part_replaced()
    part_quantum()
    part_optimal()
    part_three_sources()
    part_role()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
