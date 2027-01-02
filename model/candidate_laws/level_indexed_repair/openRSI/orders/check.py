"""Exact checks for README.md and PROOFS.md in this folder.

Run: python3 -IBS check.py   (standard library only, fixed seed)
"""
import heapq
import random
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from struct import unpack
from zipfile import ZipFile

rng = random.Random(20270102)


# ---------- finite orders ----------

def closure(n, pairs):
    below = [[False] * n for _ in range(n)]
    for a, b in pairs:
        below[a][b] = True
    for k, i, j in product(range(n), repeat=3):
        if below[i][k] and below[k][j]:
            below[i][j] = True
    return below


def incidence(n):
    """The incidence order of the complete graph with n vertices, as (size, relations)."""
    edges = list(combinations(range(n), 2))
    return n + len(edges), [(v, n + k) for k, e in enumerate(edges) for v in e]


def random_order(n, density):
    label = rng.sample(range(n), n)
    return closure(n, [(label[i], label[j]) for i, j in combinations(range(n), 2) if rng.random() < density])


def connect(less):
    """Adds the elements z_i of the section "A hyperbolic surface" in PROOFS.md, which make the covering graph connected."""
    n = len(less)
    pairs = [(a, b) for a, b in product(range(n), repeat=2) if less[a][b]]
    pairs += [(i + k, n + i) for i in range(n - 1) for k in (0, 1)]
    more = closure(2 * n - 1, pairs)
    assert is_order(more) and all(more[a][b] == less[a][b] for a, b in product(range(n), repeat=2))
    return more


def is_order(less):
    n = len(less)
    return not any(less[i][i] for i in range(n)) and all(
        less[i][k] or not (less[i][j] and less[j][k]) for i, j, k in product(range(n), repeat=3))


def convex(less, part):
    return all(y in part or not any(less[a][y] and less[y][b] for a in part for b in part) for y in range(len(less)))


def check_gluing():
    """Lemma 3: two orders that share the convex part {0,1,2} are glued along it."""
    part, groups = {0, 1, 2}, {}
    for _ in range(1500):
        less = random_order(6, rng.choice((.2, .35, .5)))
        if convex(less, part):
            groups.setdefault(tuple(less[a][b] for a in part for b in part), []).append(less)
    count = 0
    for group in groups.values():
        for X, Y in zip(group, group[1:]):
            glued = [[False] * 9 for _ in range(9)]
            inY = {0: 0, 1: 1, 2: 2, 6: 3, 7: 4, 8: 5}
            for a, b in product(range(9), repeat=2):
                if a < 6 and b < 6:
                    glued[a][b] = X[a][b]
                elif a in inY and b in inY:
                    glued[a][b] = Y[inY[a]][inY[b]]
                elif a < 6:
                    glued[a][b] = any(X[a][z] and Y[z][inY[b]] for z in part)
                else:
                    glued[a][b] = any(Y[inY[a]][z] and X[z][b] for z in part)
            assert is_order(glued) and convex(glued, set(range(6))) and convex(glued, set(inY))
            count += 1
    return count


def check_example():
    """The worked example: graph with the edges ac, cd, bd, be and the times 1.1 * height."""
    height = dict(a=0, b=0, c=1, e=1, d=2)
    less = {"ac", "cd", "ad", "bd", "be"}
    dist = {(x, y): Q(0) if x == y else Q(99) for x in height for y in height}
    for x, y in ("ac", "cd", "bd", "be"):
        dist[x, y] = dist[y, x] = Q(abs(height[x] - height[y]))
    for k, x, y in product(height, repeat=3):
        dist[x, y] = min(dist[x, y], dist[x, k] + dist[k, y])
    for x, y in product(height, repeat=2):
        if x != y:
            assert (Q(11, 10) * (height[y] - height[x]) >= dist[x, y]) == (x + y in less)
    return [int(dist[tuple(p)]) for p in ("ad", "bd", "bc", "de", "ab", "ce", "ae")]


# ---------- the explicit embedding ----------

def pants_bounds():
    """Lemma 4 with u = exp(l/2) rational, so that every hyperbolic function is rational."""
    ch = lambda u: (u + 1 / u) / 2
    sh = lambda u: (u - 1 / u) / 2
    too_small = 0
    for _ in range(400):
        u1, u2 = (1 + Q(rng.randint(1, 900), rng.choice((1, 30, 1000))) for _ in range(2))
        u3 = 1 + Q(rng.randint(1, 1700), 1000)                       # u3 <= 2.7 < e, so l3 < 2
        side = (ch(u3) + ch(u1) * ch(u2)) / (sh(u1) * sh(u2))        # cosh of the distance
        eb = [(u + 1) / (u - 1) for u in (u1, u2)]                   # exp of the widths b
        for u, x in zip((u1, u2), eb):
            assert ch(x) == ch(u) / sh(u) and sh(x) == 1 / sh(u)
        total = eb[0] * eb[1]
        assert ch(total) < side                                      # b1 + b2 < distance
        assert side <= ch(total * u3 * u3)                           # distance <= b1 + b2 + l3
        x = 1 + (u3 - 1) / 50                                        # x >= u3^(1/50) = exp(l3/100)
        too_small += side > ch(total * x)
    assert too_small > 0                                             # control: l3/100 is not enough
    for i in range(1, 9):                                            # choice of lengths: l_e <= 2^(-i-3)
        x = Q(1, 2 ** 2 ** (i + 3))                                  # exp(-L/2) < 2^(-L/2) <= x
        assert 4 * x / (1 - x * x) <= Q(1, 2 ** (i + 3))             # artanh x <= x/(1-x^2)
    return too_small


def embed(less):
    """Builds the part of the graph D that matters for a finite order, with the constants of
    PROOFS.md, and certifies every causal relation between the events. Distances on the
    surface are not computed. Their bounds come from Lemma 4 and Proposition 1. Returns the numbers of pairs."""
    n = len(less)
    covers = [(p, q) for p, q in product(range(n), repeat=2)
              if less[p][q] and not any(less[p][r] and less[r][q] for r in range(n))]
    top = max(2, 2 * len(covers))
    levels = [j for j in range(-top, top + 1) if j]
    edges = [((p, a), (p, b)) for p in range(n) for a, b in zip(levels, levels[1:])]
    edges += [((p, m), (q, -m)) for m, (p, q) in zip(range(2, top + 1, 2), covers)]
    rng.shuffle(edges)
    number = {e: i for i, e in enumerate(edges, 1)}
    out, at = {}, {}
    for e in edges:
        out.setdefault(e[0], []).append(e)
        for v in e:
            at.setdefault(v, []).append(e)
    assert max(len(x) for x in at.values()) <= 3
    # heights: the longest path with the weights 2^(i+4)
    s, open_in = {}, {v: sum(e[1] == v for e in at[v]) for v in at}
    queue = [v for v in at if not open_in[v]]
    for v in queue:
        s.setdefault(v, 0)
        for e in out.get(v, ()):
            w = e[1]
            s[w] = max(s.get(w, 0), s[v] + 2 ** (number[e] + 4))
            open_in[w] -= 1
            if not open_in[w]:
                queue.append(w)
    assert len(queue) == len(at)
    length = {e: s[e[1]] - s[e[0]] for e in edges}
    assert all(length[e] >= 2 ** (number[e] + 4) for e in edges)
    eps = {v: sum(Q(1, 2 ** (number[e] + 1)) for e in at[v]) for v in at}
    assert sum(eps.values()) <= 1
    short = {e: Q(1, 2 ** (number[e] + 3)) for e in edges}            # upper bound for l_e
    mid = [Q(s[p, -1] + s[p, 1], 2) for p in range(n)]
    time = []
    for p in range(n):
        past, stack = {(p, -1)}, [(p, -1)]
        while stack:
            for e in at[stack.pop()]:
                if e[1] in past and e[0] not in past:
                    past.add(e[0])
                    stack.append(e[0])
        time.append(mid[p] + 2 * sum(eps[v] for v in past))
        assert 0 <= time[p] - mid[p] <= 2
    related = apart = failed = 0
    timelike = lambda t, p, q, bound: bound < t[q] - t[p]
    for p in range(n):
        # directed paths from (p,1), with the upper bound for the extra length along each of them
        found, stack = {(p, 1): [((p, -1), (p, 1))]}, [(p, 1)]
        while stack:
            v = stack.pop()
            for e in out.get(v, ()):
                if e[1] not in found:
                    found[e[1]] = found[v] + [e]
                    stack.append(e[1])
        # distances in the graph from the midpoint of e_p, edges used in both directions
        half = Q(length[(p, -1), (p, 1)], 2)
        dist, heap = {}, [(half, (p, -1)), (half, (p, 1))]
        while heap:
            d, v = heapq.heappop(heap)
            if v not in dist:
                dist[v] = d
                for e in at[v]:
                    w = e[0] if e[1] == v else e[1]
                    if w not in dist:
                        heapq.heappush(heap, (d + length[e], w))
        for v in at:                                                  # a curve that leaves through c_v
            assert dist[v] + abs(s[v]) + 4 >= abs(mid[p]) + 4
        for q in range(n):
            if p == q:
                continue
            assert ((q, -1) in found) == less[p][q]                   # reachability rule
            half_q = Q(length[(q, -1), (q, 1)], 2)
            graph = min(dist[q, -1], dist[q, 1]) + half_q
            if less[p][q]:
                path = found[q, -1] + [((q, -1), (q, 1))]
                extra = sum(short[f] for f in path) / 2
                for f, g in zip(path, path[1:]):                      # third boundary curve at each vertex
                    third = [short[e] for e in at[f[1]] if e not in (f, g)]
                    extra += third[0] if third else min(short[f], short[g])
                assert graph == mid[q] - mid[p]
                assert timelike(time, p, q, graph + extra)
                failed += not timelike(mid, p, q, graph + extra)      # control: the times s_p
                related += 1
            elif not less[q][p] and p < q:
                lower = min(graph, abs(mid[p]) + abs(mid[q]) + 8)
                assert lower >= abs(mid[q] - mid[p]) + 8
                assert lower > abs(time[q] - time[p])                 # no causal curve
                apart += 1
    assert failed == related
    return related, apart


# ---------- planes and three dimensions ----------

def crossings(points, n):
    turn = lambda a, b, c: (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    total = 0
    for (a, b), (c, d) in combinations(combinations(range(n), 2), 2):
        if len({a, b, c, d}) == 4:
            a, b, c, d = (points[i] for i in (a, b, c, d))
            total += turn(a, b, c) * turn(a, b, d) < 0 and turn(c, d, a) * turn(c, d, b) < 0
    return total


def draw(n, trials):
    seen = []
    while len(seen) < trials:
        points = [(rng.randint(0, 10 ** 6), rng.randint(0, 10 ** 6)) for _ in range(n)]
        seen.append(crossings(points, n))
    return seen


def realizes(events, n):
    """True if the events, (time, position), have exactly the relations of incidence(n) in flat spacetime."""
    size, pairs = incidence(n)
    less = closure(size, pairs)
    for a, b in product(range(size), repeat=2):
        if a != b:
            dt = events[b][0] - events[a][0]
            gap = sum((x - y) ** 2 for x, y in zip(events[a][1], events[b][1]))
            if (dt > 0 and dt * dt >= gap) != less[a][b]:
                return False
    return True


def flat_k4():
    """The incidence order of K4 in dimension 2+1: three corners and a later event in the middle."""
    return [(5, (0, 0)), (0, (0, 10)), (0, (-9, -5)), (0, (9, -5)),
            (Q(38, 5), (0, Q(5, 2))), (Q(15, 2) + Q(3, 10), (Q(-9, 4), Q(-5, 4))), (Q(15, 2) + Q(3, 10), (Q(9, 4), Q(-5, 4))),
            (Q(191, 20), (-5, 3)), (Q(191, 20), (5, 3)), (Q(19, 2), (0, Q(-27, 5)))]


def flat_k5():
    """K5 in dimension 3+1. Vertices (k,k^2,k^3) at time 0. The polynomial |x(k)-c|^2-r^2 is
    (k-i)^2 (k-j)^2 (k^2+2sk+b) with s=i+j and a quadratic factor without real zeros."""
    events = [(Q(0), (k, k ** 2, k ** 3)) for k in range(1, 6)]
    for i, j in combinations(range(1, 6), 2):
        s, m = i + j, i * j
        square = [m * m, -2 * s * m, s * s + 2 * m, -2 * s, 1]
        factor = [1 + 3 * s * s - 2 * m, 2 * s, 1]
        poly = [sum(square[a] * factor[d - a] for a in range(5) if 0 <= d - a < 3) for d in range(7)]
        assert poly[4:] == [1, 0, 1]
        c = (Q(-poly[1], 2), Q(1 - poly[2], 2), Q(-poly[3], 2))
        r2 = sum(x * x for x in c) - poly[0]
        r = Q(isqrt(int(r2 * 10 ** 12)) + 1, 10 ** 6)                 # slightly more than the radius
        events.append((r, c))
    return events


# ---------- curvature ----------

def inverse(m):
    n = len(m)
    a = [list(row) + [Q(i == j) for j in range(n)] for i, row in enumerate(m)]
    for i in range(n):
        k = next(k for k in range(i, n) if a[k][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(n):
            if j != i and a[j][i]:
                f = a[j][i]
                a[j] = [x - f * y for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a]


def christoffel(g, dg):
    R, inv = range(len(g)), inverse(g)
    low = [[[(dg[b][a][c] + dg[c][a][b] - dg[a][b][c]) / 2 for c in R] for b in R] for a in R]
    return inv, low, [[[sum(inv[a][e] * low[e][b][c] for e in R) for c in R] for b in R] for a in R]


def ricci(g, dg, ddg):
    """Ricci tensor at a point from the metric, dg[c] = d_c g and ddg[c][d] = d_c d_d g."""
    R = range(len(g))
    inv, low, up = christoffel(g, dg)

    def d_up(d, a, b, c):
        total = Q(0)
        for e in R:
            if inv[a][e]:
                total += inv[a][e] * (ddg[d][b][e][c] + ddg[d][c][e][b] - ddg[d][e][b][c]) / 2
                total -= inv[a][e] * sum(dg[d][e][f] * up[f][b][c] for f in R)
        return total

    return [[sum(d_up(a, a, b, c) - d_up(c, a, b, a) + sum(up[a][a][e] * up[e][b][c] - up[a][c][e] * up[e][b][a] for e in R)
                 for a in R) for c in R] for b in R]


small = lambda: Q(rng.randint(-9, 9), rng.randint(2, 9))


def jet(n):
    """Random value, gradient and second derivatives of a positive function."""
    second = [[small() for _ in range(n)] for _ in range(n)]
    return Q(rng.randint(3, 12), 4), [small() for _ in range(n)], [[second[min(i, j)][max(i, j)] for j in range(n)] for i in range(n)]


def times(f, g, n):
    return (f[0] * g[0], [f[1][a] * g[0] + f[0] * g[1][a] for a in range(n)],
            [[f[2][a][b] * g[0] + f[1][a] * g[1][b] + f[1][b] * g[1][a] + f[0] * g[2][a][b] for b in range(n)] for a in range(n)])


def metric(entries, n):
    """Metric with the given jets as entries: entries[i,j] with i<=j, others zero."""
    zero = (Q(0), [Q(0)] * n, [[Q(0)] * n for _ in range(n)])
    e = [[entries.get((min(i, j), max(i, j)), zero) for j in range(n)] for i in range(n)]
    R = range(n)
    return ([[e[i][j][0] for j in R] for i in R], [[[e[i][j][1][c] for j in R] for i in R] for c in R],
            [[[[e[i][j][2][c][d] for j in R] for i in R] for d in R] for c in R])


def lift(f, n, where):
    """A jet in the coordinates 'where' regarded as a jet in n coordinates."""
    first, second = [Q(0)] * n, [[Q(0)] * n for _ in range(n)]
    for a, x in enumerate(where):
        first[x] = f[1][a]
        for b, y in enumerate(where):
            second[x][y] = f[2][a][b]
    return f[0], first, second


def check_ricci():
    for n in (2, 2, 3, 3):                                            # Ricci identity and conformal formula, general metric h
        space = {(i, j): jet(n) for i in range(n) for j in range(i, n)}
        for i in range(n):
            space[i, i] = (space[i, i][0] + 12, *space[i, i][1:])
        hm = metric(space, n)
        rh = ricci(*hm)
        lam, T = Q(rng.randint(1, 9), 4), Q(rng.randint(1, 9), 5)
        square = lift((lam ** 2 * T ** 2, [2 * lam ** 2 * T], [[2 * lam ** 2]]), n + 1, [0])
        full = {(i + 1, j + 1): times(square, lift(f, n + 1, range(1, n + 1)), n + 1) for (i, j), f in space.items()}
        full[0, 0] = lift((Q(-1), [Q(0)], [[Q(0)]]), n + 1, [0])
        rg = ricci(*metric(full, n + 1))
        for a, b in product(range(n + 1), repeat=2):
            assert rg[a][b] == (rh[a - 1][b - 1] + (n - 1) * lam ** 2 * hm[0][a - 1][b - 1] if a and b else 0)
        # conformal change h = f^2 h1 with f = 1/delta
        d = jet(n)
        f = (1 / d[0], [-x / d[0] ** 2 for x in d[1]],
             [[2 * d[1][a] * d[1][b] / d[0] ** 3 - d[2][a][b] / d[0] ** 2 for b in range(n)] for a in range(n)])
        rc = ricci(*metric({k: times(times(f, f, n), e, n) for k, e in space.items()}, n))
        inv, _, up = christoffel(hm[0], hm[1])
        R = range(n)
        hess = [[d[2][a][b] - sum(up[c][a][b] * d[1][c] for c in R) for b in R] for a in R]
        lap = sum(inv[a][b] * hess[a][b] for a in R for b in R)
        grad = sum(inv[a][b] * d[1][a] * d[1][b] for a in R for b in R)
        for a, b in product(R, repeat=2):
            assert rc[a][b] == rh[a][b] + (n - 2) * hess[a][b] / d[0] + (lap / d[0] - (n - 1) * grad / d[0] ** 2) * hm[0][a][b]
    for n in (3, 4):                                                  # static metrics: t, y, half-space coordinates of F
        N = n + 1
        V, A = jet(1), jet(1)
        z = Q(rng.randint(2, 9), 3)
        plane = lift((z ** -2, [-2 * z ** -3], [[6 * z ** -4]]), N, [N - 1])
        V2, A2 = (lift(times(x, x, 1), N, [1]) for x in (V, A))
        entries = {(0, 0): (-V2[0], [-x for x in V2[1]], [[-x for x in row] for row in V2[2]]),
                   (1, 1): lift((Q(1), [Q(0)], [[Q(0)]]), N, [0])}
        entries.update({(i, i): times(A2, plane, N) for i in range(2, N)})
        g = metric(entries, N)
        rg = ricci(*g)
        r0, rx, rf = warped(n, V[1][0] / V[0], V[2][0][0] / V[0], A[1][0] / A[0], A[2][0][0] / A[0], 1 / A[0] ** 2)
        for a, b in product(range(N), repeat=2):
            assert rg[a][b] == ((r0, rx, *[rf] * (n - 1))[a] * abs(g[0][a][a]) if a == b else 0)
        v, v1, v2, a, a1, a2 = V[0], V[1][0], V[2][0][0], A[0], A[1][0], A[2][0][0]
        scalar = -r0 + rx + (n - 1) * rf
        assert 2 * r0 + scalar == -Q(n - 1) / a ** 2 * (2 * a * a2 + (n - 2) * (a1 ** 2 + 1))      # density inequality
        f1 = v1 / a - v * a1 / a ** 2                                                            # f = V/A
        f2 = v2 / a - 2 * v1 * a1 / a ** 2 - v * a2 / a ** 2 + 2 * v * a1 ** 2 / a ** 3
        left = a ** n * f2 + n * a ** (n - 1) * a1 * f1
        assert a ** n * (v / a) * (r0 + rf) == left - (n - 2) * a ** (n - 2) * (v / a)              # null inequality


def warped(n, v1, v2, a1, a2, curv):
    """Ricci entries of -V^2dt^2+dy^2+A^2h_F from V'/V, V''/V, A'/A, A''/A and 1/A^2."""
    return v2 + (n - 1) * a1 * v1, -v2 - (n - 1) * a2, -a2 - a1 * v1 - (n - 2) * (a1 * a1 + curv)


def static(n, xi):
    """r_0, r_xi, r_F and G_00 of the static metric, divided by w = exp(-2 xi^2)."""
    q = xi * xi
    # logarithmic derivatives in xi and their derivatives; dy/dxi = exp(xi^2)/sqrt(1+xi^2)
    a, da = 2 * xi, Q(2)
    v, dv = 1 / xi + 2 * xi - xi / (1 + q), -1 / q + 2 - (1 - q) / (1 + q) ** 2
    c = xi / (1 + q) - 2 * xi
    k = 1 + q                                                         # (dxi/dy)^2 = k w
    r0 = k * (v * v + dv + c * v) + (n - 1) * k * a * v
    rx = -k * (v * v + dv + c * v) - (n - 1) * k * (a * a + da + c * a)
    rf = -k * (a * a + da + c * a) - k * a * v - (n - 2) * (k * a * a + 1)
    return r0, rx, rf, r0 + (-r0 + rx + (n - 1) * rf) / 2


def exp_bounds(x, terms=90):
    term = total = Q(1)
    for k in range(1, terms):
        term = term * x / k
        total += term
    return total, total + term * x / terms / (1 - x / (terms + 1))


def check_static():
    for n in range(3, 9):
        for _ in range(25):
            xi = Q(rng.randint(1, 60), rng.randint(1, 20))
            q = xi * xi
            r0, rx, rf, g00 = static(n, xi)
            assert r0 == 2 * (n - 1) * (1 + 2 * q + 2 * q * q) + 4 * (1 + q) - 2 / (1 + q) >= 0
            assert r0 + rx == 4 * (n - 1) * q * q >= 0 and r0 + rf == n - 2 + 2 * q / (1 + q) >= 0
            assert g00 == -Q(n - 1, 2) * (1 + 2 * q) * (n + 2 + 2 * (n - 2) * q) < 0

    def dominant(minus_lam, xi):
        r0, rx, rf, g00 = static(3, xi)
        low, high = exp_bounds(2 * xi * xi)
        values = [2 * g00 - (r0 + r) for r in (rx, rf)]               # negative, times w, plus 2 minus_lam
        if all(x / low + 2 * minus_lam >= 0 for x in values):
            return True
        assert any(x / high + 2 * minus_lam < 0 for x in values)
        return False

    grid = [Q(k, 20) for k in range(1, 81)]
    assert all(dominant(6, xi) for xi in grid)
    assert not all(dominant(5, xi) for xi in grid)                    # control: too small a constant fails
    r0 = static(3, Q(3))[0]
    assert r0 / exp_bounds(Q(18))[0] < 6                              # strong condition with Lambda=-6 needs r_0 >= 6


# ---------- contact graphs of the law ----------

FACES = ((0, 1, 2), (0, 3, 1), (0, 2, 4), (0, 6, 3), (0, 4, 6), (1, 5, 2), (1, 3, 7), (1, 7, 5), (2, 8, 4), (2, 5, 8),
         (3, 6, 9), (3, 9, 7), (4, 10, 6), (4, 8, 10), (5, 7, 11), (5, 11, 8), (6, 10, 9), (7, 9, 11), (8, 11, 10), (9, 10, 11))
PATCH = Path(__file__).resolve().parents[2] / "data" / "L202-321-equal-stock-original.npz"
PATCH_SHA256 = "e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a"


def sphere(level):
    """The three neighbours of each home, in cyclic order, on a complete sphere."""
    homes = [tuple(f) for f in FACES]
    for _ in range(level):
        middle = {}
        point = lambda a, b: middle.setdefault(frozenset((a, b)), ("m", a, b))
        homes = [t for a, b, c in homes for x, y, z in [(point(a, b), point(b, c), point(c, a))]
                 for t in ((a, x, z), (b, y, x), (c, z, y), (x, y, z))]
        names = {v: i for i, v in enumerate(dict.fromkeys(v for t in homes for v in t))}
        homes = [tuple(names[v] for v in t) for t in homes]
    side = {(t[k], t[(k + 1) % 3]): h for h, t in enumerate(homes) for k in range(3)}
    return [[side[t[(k + 1) % 3], t[k]] for k in range(3)] for t in homes]


def patch():
    """The same table for the bounded Level 202 patch, from the opening file of the law."""
    data = PATCH.read_bytes()
    assert sha256(data).hexdigest() == PATCH_SHA256
    with ZipFile(PATCH) as z:
        raw = z.read("near.npy")
    start = 10 + unpack("<H", raw[8:10])[0]
    assert raw[:7] == b"\x93NUMPY\x01" and b"'<i4', 'fortran_order': False, 'shape': (3227, 3)" in raw[:start]
    x = unpack("<%di" % (3 * 3227), raw[start:])
    return [[v if v < 3226 else None for v in x[3 * h:3 * h + 3]] for h in range(3226)]      # last row: boundary


def register_surface(near):
    """Registers, contacts and rings of registers. Each step leads to the opposite lane."""
    back = {}
    for h, row in enumerate(near):
        for k, v in enumerate(row):
            if v is not None:
                j, = (j for j in range(3) if near[v][j] == h)
                back[h, k] = j
    seen, rings = set(), 0
    for (h, k), lane in product(back, (0, 1)):
        step = (h, k, lane)
        rings += step not in seen
        while step not in seen:
            seen.add(step)
            a, i, l = step
            b, j = near[a][i], (back[a, i] + 1) % 3
            while (b, j) not in back:
                j = (j + 1) % 3
            step = (b, j, 1 - l)
    reached, stack = {(0, 0)}, [(0, 0)]
    while stack:
        h, l = stack.pop()
        for v in near[h]:
            if v is not None and (v, 1 - l) not in reached:
                reached.add((v, 1 - l))
                stack.append((v, 1 - l))
    assert len(reached) == 2 * len(near)                              # connected
    return 2 * len(near), len(back), rings


def check_contacts():
    for level in range(4):
        v, e, f = register_surface(sphere(level))
        assert v == 40 * 4 ** level and v - e + f == -8
    print("Contact graph of the registers, complete spheres of level 0 to 3: surface of genus 5")
    if PATCH.exists():
        v, e, f = register_surface(patch())
        assert (v, e, f) == (6452, 9500, 3050) and v - e + f == 2
        print("Contact graph of the registers, bounded Level 202 patch: 6452 - 9500 + 3050 = 2, planar")
    else:
        print("NOT TESTED: the file of the Level 202 patch is missing in this checkout")


if __name__ == "__main__":
    assert check_example() == [2, 2, 3, 3, 4, 4, 5]
    print("Worked example: distances and all relations of the table correct")
    print("Lemma 3: %d pairs of orders glued along a convex part, all results are orders" % check_gluing())
    print("Lemma 4: both bounds exact on 400 pairs of pants; control with l_3/100 fails on %d of them" % pants_bounds())
    size, pairs = incidence(5)
    r, s = embed(closure(size, pairs))
    assert (size, r, s) == (15, 20, 85)
    print("Order of K5 on the surface, by the bounds of Lemma 4 and Proposition 1: %d pairs timelike, %d without causal curve" % (r, s))
    total = [embed(connect(random_order(rng.randint(4, 6), .4))) for _ in range(12)]
    print("12 random orders with the added elements z: %d related and %d incomparable pairs correct" % tuple(map(sum, zip(*total))))
    print("Control: with the times s_p the same test fails for every related pair")
    odd, four = draw(5, 300), draw(4, 300)
    assert all(x % 2 for x in odd) and 0 in four
    print("K5 in the plane: odd number of crossings of independent edges in 300 of 300 drawings; K4 has drawings with none")
    bad = flat_k4()
    bad[0] = (0, (0, 0))
    assert realizes(flat_k4(), 4) and not realizes(bad, 4) and realizes(flat_k5(), 5)
    print("Flat spacetime: order of K4 realized in dimension 2+1, order of K5 in dimension 3+1")
    check_ricci()
    check_static()
    print("Curvature: Ricci identity, conformal formula, density and null inequality exact on random jets")
    print("Static metric: curvature entries exact for n = 3..8 at 25 points each")
    print("Static metric, n = 3: dominant condition holds on the grid for Lambda = -6, control Lambda = -5 fails")
    check_contacts()
    print("all checks passed")
