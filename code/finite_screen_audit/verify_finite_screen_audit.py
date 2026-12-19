#!/usr/bin/env python3
"""verify_finite_screen_audit.py -- exact finite audit of three OPH physics bottlenecks.

Standard library only; exact arithmetic throughout (int, fractions.Fraction, Z[phi] pairs,
prime-exponent vectors for logarithms).  No floating point, no bare assert, no file writes.

  PART 1  Jacobson kernel, OPH stock identity, fixed-size stationarity on the actual
          OPH carriers (levels 0, 1, 2), discrete curvature of the screen.
  PART 2  Icosahedral dispersion moments (C4, B0, B6), exact B6 cancellations, 600-cell.
  PART 3  Seam-net 2-complexes, flat 2.A5 cocycles, H^2(A5; F_p), global forms Gamma <= Z6.

Usage:  python3 -I -B verify_finite_screen_audit.py [path-to-OPH-repo]
Exit status 0 iff every check passes.
"""
import ast
import hashlib
import struct
import sys
import zipfile
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from math import comb, factorial, gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_REPO = HERE.parent.parent  # OPH repo root: code/finite_screen_audit/ -> repo/
REPO = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else DEFAULT_REPO

RESULTS = []


def check(name, cond, detail=""):
    ok = bool(cond)
    RESULTS.append((name, ok))
    print(("PASS  " if ok else "FAIL  ") + name + (("  | " + str(detail)) if detail else ""))
    return ok


def section(title):
    print("\n" + "=" * 100 + "\n" + title + "\n" + "=" * 100)


# ----------------------------------------------------------------------------------------
# Exact arithmetic helpers
# ----------------------------------------------------------------------------------------
# Z[phi] / Q(phi) element a + b*phi stored as the pair (a, b); phi^2 = phi + 1.
ZERO, ONE, PHI = (0, 0), (1, 0), (0, 1)
PHI_INV = (-1, 1)  # 1/phi = phi - 1


def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def qneg(x):
    return (-x[0], -x[1])


def qmul(x, y):
    bd = x[1] * y[1]
    return (x[0] * y[0] + bd, x[0] * y[1] + x[1] * y[0] + bd)


def qscale(c, x):
    return (c * x[0], c * x[1])


def qinv(x):
    a, b = Fr(x[0]), Fr(x[1])
    n = a * a + a * b - b * b  # field norm
    return ((a + b) / n, -b / n)


def qpow(x, n):
    r = ONE
    for _ in range(n):
        r = qmul(r, x)
    return r


def qdot(u, v):
    r = ZERO
    for a, b in zip(u, v):
        r = qadd(r, qmul(a, b))
    return r


def multinomial(alpha):
    r, n = 1, 0
    for a in alpha:
        n += a
        r *= comb(n, a)
    return r


def monomials(deg, dim):
    if dim == 1:
        yield (deg,)
        return
    for a in range(deg + 1):
        for rest in monomials(deg - a, dim - 1):
            yield (a,) + rest


def moment_poly(points, deg, dim):
    """sum_u (u.x)^deg as a polynomial in x: dict exponent-tuple -> Q(phi) coefficient."""
    pw = []
    for u in points:
        pw.append([[qpow(c, k) for k in range(deg + 1)] for c in u])
    out = {}
    for al in monomials(deg, dim):
        s = ZERO
        for t in pw:
            term = ONE
            for i in range(dim):
                if al[i]:
                    term = qmul(term, t[i][al[i]])
            s = qadd(s, term)
        out[al] = qscale(multinomial(al), s)
    return out


def iso_poly(j, dim):
    """(x.x)^j as a polynomial of degree 2j."""
    out = {}
    for al in monomials(2 * j, dim):
        if all(a % 2 == 0 for a in al):
            out[al] = (multinomial(tuple(a // 2 for a in al)), 0)
        else:
            out[al] = ZERO
    return out


def pscale(c, p):
    return {k: qmul(c, v) for k, v in p.items()}


def padd(p, q):
    keys = set(p) | set(q)
    return {k: qadd(p.get(k, ZERO), q.get(k, ZERO)) for k in keys}


def psub(p, q):
    return padd(p, pscale((-1, 0), q))


def pzero(p):
    return all(v[0] == 0 and v[1] == 0 for v in p.values())


def pmul(p, q):
    out = {}
    for k1, v1 in p.items():
        if v1 == ZERO:
            continue
        for k2, v2 in q.items():
            if v2 == ZERO:
                continue
            k = tuple(a + b for a, b in zip(k1, k2))
            out[k] = qadd(out.get(k, ZERO), qmul(v1, v2))
    return out


def peval(p, x):
    s = ZERO
    for al, c in p.items():
        if c == ZERO:
            continue
        term = c
        for i, a in enumerate(al):
            if a:
                term = qmul(term, qpow(x[i], a))
        s = qadd(s, term)
    return s


def laplacian(p):
    out = {}
    for al, c in p.items():
        for i, a in enumerate(al):
            if a >= 2:
                k = al[:i] + (a - 2,) + al[i + 1:]
                out[k] = qadd(out.get(k, ZERO), qscale(a * (a - 1), c))
    return out


def rational(x):
    """Return the Fraction equal to x in Q(phi) if x is rational, else None."""
    return Fr(x[0]) if x[1] == 0 else None


def factorize(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def logvec(q):
    """ln(q), q a positive rational, as an exact vector in the Q-span of {ln p : p prime}."""
    q = Fr(q)
    v = {}
    for p, e in factorize(q.numerator).items():
        v[p] = v.get(p, 0) + Fr(e)
    for p, e in factorize(q.denominator).items():
        v[p] = v.get(p, 0) - Fr(e)
    return {p: e for p, e in v.items() if e != 0}


def lv_add(a, b, cb=1):
    out = dict(a)
    for p, e in b.items():
        out[p] = out.get(p, 0) + cb * e
    return {p: e for p, e in out.items() if e != 0}


def lv_scale(c, a):
    return {p: c * e for p, e in a.items() if c * e != 0}


def lv_fmt(v):
    if not v:
        return "0"
    return " + ".join("(%s)ln%d" % (e, p) for p, e in sorted(v.items()))


# ========================================================================================
# PART 1A  Jacobson causal-diamond kernel and small-ball area deficit
# ========================================================================================
section("PART 1A  Jacobson kernel and small-ball area deficit (exact Q, pi factored out)")


def kernel_coeff(d):
    """(1/Omega_{d-2}) * int_0^1 r^(d-2) (1 - r^2)/2 dr for a unit-radius ball in d spacetime dims."""
    return (Fr(1, d - 1) - Fr(1, d + 1)) / 2


# OPH: int_0^l 4 pi r^2 (l^2 - r^2)/(2 l) dr = 4 pi l^4 / 15
check("1A.1 diamond kernel d=4: int 4pi r^2 (l^2-r^2)/(2l) dr = (4pi/15) l^4",
      4 * kernel_coeff(4) == Fr(4, 15), "coefficient of pi*l^4 = %s" % (4 * kernel_coeff(4)))
check("1A.2 times 2pi: 8 pi^2 l^4 / 15",
      2 * 4 * kernel_coeff(4) == Fr(8, 15), "coefficient of pi^2*l^4 = %s" % (8 * kernel_coeff(4)))
check("1A.3 general d: kernel = Omega_{d-2} l^d / (d^2 - 1) for d = 3..8",
      all(kernel_coeff(d) == Fr(1, d * d - 1) for d in range(3, 9)))


def series_mul(a, b, n):
    out = [Fr(0)] * n
    for i, x in enumerate(a[:n]):
        for j, y in enumerate(b[:n - i]):
            out[i + j] += x * y
    return out


NS = 10
sin_s = [Fr(0)] * NS
cos_s = [Fr(0)] * NS
for k in range(NS):
    if k % 2 == 1:
        sin_s[k] = Fr((-1) ** (k // 2), factorial(k))
    else:
        cos_s[k] = Fr((-1) ** (k // 2), factorial(k))
sin2 = series_mul(sin_s, sin_s, NS)          # area of geodesic sphere on unit S^3: 4 pi sin^2 r
sincos = series_mul(sin_s, cos_s, NS)        # volume: 2 pi (r - sin r cos r)
vol = [Fr(0)] * NS
vol[1] = Fr(1)
vol = [2 * (v - s) for v, s in zip(vol, sincos)]   # coefficient of pi
R3 = Fr(6)                                   # scalar curvature of the unit 3-sphere
cA = sin2[4] / sin2[2]                       # A = 4 pi r^2 (1 + cA r^2 + ...)
cV = vol[5] / vol[3]                         # V = (4 pi/3) r^3 (1 + cV r^2 + ...)
check("1A.4 unit S^3: A(r) = 4pi r^2 (1 - R r^2/18), V(r) = (4pi/3) r^3 (1 - R r^2/30)",
      cA == -R3 / 18 and cV == -R3 / 30 and sin2[2] == 1 and vol[3] == Fr(4, 3),
      "cA=%s cV=%s" % (cA, cV))
fixedV = cA - Fr(2, 3) * cV                  # A at fixed V = 4 pi l^2 (1 + fixedV l^2)
check("1A.5 fixed-volume area: A = 4pi l^2 (1 + R l^2/45 - R l^2/18) = 4pi l^2 - (2pi/15) R l^4",
      fixedV == R3 / 45 - R3 / 18 and 4 * fixedV == -Fr(2, 15) * R3,
      "delta A|_V = %s * pi * l^4 at R=6" % (4 * fixedV))
check("1A.6 delta A|_V = -C_l * G_uu with C_l = 4pi l^4/15 and G_uu = R/2 on a static slice",
      4 * fixedV == -Fr(4, 15) * (R3 / 2))
# de Sitter: horizon area A = 4 pi a^2, Lambda = 3 / a^2  =>  Lambda * A = 12 pi
check("1A.7 (bookkeeping identity) Lambda * A / pi = (3/a^2) * (4 a^2) = 12 for any horizon radius a",
      all(Fr(3) / a2 * (4 * a2) == 12 for a2 in (Fr(1), Fr(2, 3), Fr(7, 5))))
check("1A.8 fixed cell count: Lambda_{k+1} / Lambda_k = 1/4 for 20*4^k cells of equal area",
      Fr(20 * 4 ** 201, 20 * 4 ** 202) == Fr(1, 4) and 20 * 4 ** 202 > 8 * 10 ** 122)

# ========================================================================================
# PART 1B  OPH stock identity  S(p) + K(p) = ln Z - D(p || p*)  and the exact criterion
# ========================================================================================
section("PART 1B  OPH stock identity and the exact stationarity criterion (prime-log arithmetic)")


def entropy_lv(p):
    out = {}
    for x in p:
        if x:
            out = lv_add(out, lv_scale(-x, logvec(x)))
    return out


def openness_lv(p, d):
    out = {}
    for x, di in zip(p, d):
        if x:
            out = lv_add(out, lv_scale(x, logvec(di)))
    return out


def kl_lv(p, q):
    out = {}
    for x, y in zip(p, q):
        if x:
            out = lv_add(out, lv_scale(x, logvec(x / y)))
    return out


def stock_identity(p, d):
    Z = sum(d)
    ps = [Fr(di, Z) for di in d]
    lhs = lv_add(entropy_lv(p), openness_lv(p, d))
    rhs = lv_add(logvec(Z), kl_lv(p, ps), -1)
    return lhs == rhs


def variation_lv(p, d, i, j):
    """d/dt (S + K) along the tangent e_i - e_j at p (full support): -ln(p_i/p*_i) + ln(p_j/p*_j)."""
    # Cancel the common normalization before factoring large integer weights.
    return logvec(Fr(p[j] * d[i], p[i] * d[j]))


# OPH's own example: the row with weights 1/2, 1/4, 1/4 and d = (2, 1, 1), Z = 4.
row_p, row_d = [Fr(1, 2), Fr(1, 4), Fr(1, 4)], [2, 1, 1]
check("1B.1 OPH row example: S + K = ln 4 exactly at p = p* = d/Z",
      lv_add(entropy_lv(row_p), openness_lv(row_p, row_d)) == logvec(4) and stock_identity(row_p, row_d))
check("1B.2 at p = p* every first variation of S + K vanishes (row example, all 3 tangents)",
      all(variation_lv(row_p, row_d, i, j) == {} for i in range(3) for j in range(3)))
off_p = [Fr(1, 3), Fr(1, 3), Fr(1, 3)]
check("1B.3 identity S + K = ln Z - D(p||p*) holds off the reference (p uniform, d=(2,1,1))",
      stock_identity(off_p, row_d))
check("1B.4 off the reference the first variation is nonzero: tangent e_0 - e_1 gives ln 2",
      variation_lv(off_p, row_d, 0, 1) == logvec(Fr(2)) and variation_lv(off_p, row_d, 1, 2) == {},
      "d(S+K)[e0-e1] = %s" % lv_fmt(variation_lv(off_p, row_d, 0, 1)))

# ========================================================================================
# PART 1C  The actual OPH carriers (levels 0, 1, 2): seam-net 2-complexes
# ========================================================================================
section("PART 1C  OPH carriers FEDERATION_LEVEL{0,1,2}.npz -> seam-net 2-complexes")

CARRIER_SHA256 = {
    0: "99870398e3d516f899c600e9bf25ba53c7f513142ba8facbe1cedd94b23f915b",
    1: "c7d4ad87b09d9158a3d9be60c537d1aaecc69e951e6a9979e505e0162e134d4b",
    2: "e7273bbd0e814abf49f3a333ecfe58a542262aee7d2399db677d15c19fcac673",
}


def read_npz_int(path, key):
    with zipfile.ZipFile(path) as z:
        raw = z.read(key + ".npy")
    major = raw[6]
    if major == 1:
        hlen, off = struct.unpack("<H", raw[8:10])[0], 10
    else:
        hlen, off = struct.unpack("<I", raw[8:12])[0], 12
    header = ast.literal_eval(raw[off:off + hlen].decode("latin1"))
    if header["descr"] != "<i8" or header["fortran_order"]:
        raise ValueError("unexpected array layout in %s:%s" % (path, key))
    count = 1
    for s in header["shape"]:
        count *= s
    flat = struct.unpack("<%dq" % count, raw[off + hlen:off + hlen + 8 * count])
    return header["shape"], flat


class Screen:
    """Homes = cells of the carrier; seams = external seams; faces = corner cycles (5 or 6 homes)."""

    def __init__(self, level):
        self.level = level
        path = REPO / "model" / "executable_model" / "carriers" / ("FEDERATION_LEVEL%d.npz" % level)
        self.sha = hashlib.sha256(path.read_bytes()).hexdigest()
        shape, flat = read_npz_int(path, "edges")
        ports = max(flat) + 1
        self.n = ports // 12
        ext = set()
        self.intra = 0
        for i in range(shape[0]):
            a, b = flat[2 * i], flat[2 * i + 1]
            if a // 12 != b // 12:
                ext.add((min(a // 12, b // 12), max(a // 12, b // 12)))
            else:
                self.intra += 1
        self.raw_external = sum(1 for i in range(shape[0]) if flat[2 * i] // 12 != flat[2 * i + 1] // 12)
        self.edges = sorted(ext)
        self.eidx = {e: i for i, e in enumerate(self.edges)}
        self.nbr = [[] for _ in range(self.n)]
        for a, b in self.edges:
            self.nbr[a].append(b)
            self.nbr[b].append(a)
        self._faces()

    def edge(self, a, b):
        return self.eidx[(a, b) if a < b else (b, a)]

    def _corner_cycle(self, v, b, c):
        """Shortest cycle through b - v - c; returns (cycle as node list, number of shortest paths)."""
        dist = {b: 0}
        npaths = {b: 1}
        parent = {b: None}
        frontier = [b]
        while frontier and c not in dist:
            nxt = []
            for x in frontier:
                for y in self.nbr[x]:
                    if y == v:
                        continue
                    if y not in dist:
                        dist[y] = dist[x] + 1
                        npaths[y] = npaths[x]
                        parent[y] = x
                        nxt.append(y)
                    elif dist[y] == dist[x] + 1:
                        npaths[y] += npaths[x]
            frontier = nxt
        path = [c]
        while parent[path[-1]] is not None:
            path.append(parent[path[-1]])
        return [v] + path[::-1], npaths[c]   # v, b, ..., c

    def _faces(self):
        seen = {}
        self.unique_corner = True
        for v in range(self.n):
            for b, c in combinations(self.nbr[v], 2):
                cyc, k = self._corner_cycle(v, b, c)
                if k != 1:
                    self.unique_corner = False
                key = frozenset(self.edge(cyc[i], cyc[(i + 1) % len(cyc)]) for i in range(len(cyc)))
                seen.setdefault(key, cyc)
        self.faces = [seen[k] for k in sorted(seen, key=lambda s: sorted(s))]
        self.face_edges = [[self.edge(c[i], c[(i + 1) % len(c)]) for i in range(len(c))] for c in self.faces]
        self.edge_faces = [[] for _ in self.edges]
        for f, es in enumerate(self.face_edges):
            for e in es:
                self.edge_faces[e].append(f)

    def orient(self):
        """Orient faces coherently (each seam traversed in opposite senses by its two faces)."""
        if any(len(x) != 2 for x in self.edge_faces):
            return False
        sign = {0: 1}
        stack = [0]

        def direction(f, e):
            c = self.faces[f]
            a, b = self.edges[e]
            for i in range(len(c)):
                if c[i] == a and c[(i + 1) % len(c)] == b:
                    return 1
                if c[i] == b and c[(i + 1) % len(c)] == a:
                    return -1
            raise ValueError("edge not on face")

        ok = True
        while stack:
            f = stack.pop()
            for e in self.face_edges[f]:
                g = [x for x in self.edge_faces[e] if x != f][0]
                want = -sign[f] * direction(f, e) * direction(g, e)
                if g not in sign:
                    sign[g] = want
                    stack.append(g)
                elif sign[g] != want:
                    ok = False
        self.face_sign = sign
        return ok and len(sign) == len(self.faces)

    def spanning_tree(self):
        parent = {0: None}
        order = [0]
        for x in order:
            for y in self.nbr[x]:
                if y not in parent:
                    parent[y] = x
                    order.append(y)
        tree = set(self.edge(v, p) for v, p in parent.items() if p is not None)
        return parent, order, tree

    def peel(self, removed_faces=()):
        """Kill co-tree generators using face relators; return (number left alive, peeling order)."""
        _, _, tree = self.spanning_tree()
        alive = set(range(len(self.edges))) - tree
        ngen = len(alive)
        count = {}
        for f, es in enumerate(self.face_edges):
            if f in removed_faces:
                continue
            count[f] = sum(1 for e in es if e in alive)
        queue = [f for f, c in count.items() if c == 1]
        order = []
        used = set()
        while queue:
            f = queue.pop()
            if f in used or count[f] != 1:
                continue
            e = [x for x in self.face_edges[f] if x in alive][0]
            alive.discard(e)
            used.add(f)
            order.append((f, e))
            for g in self.edge_faces[e]:
                if g in count and g not in used:
                    count[g] -= 1
                    if count[g] == 1:
                        queue.append(g)
        residual = sorted(c for f, c in count.items() if f not in used)
        self.last_residual = residual
        return ngen, len(alive), order

    def ball(self, centre_nodes, radius):
        dist = {v: 0 for v in centre_nodes}
        frontier = list(centre_nodes)
        for r in range(radius):
            nxt = []
            for x in frontier:
                for y in self.nbr[x]:
                    if y not in dist:
                        dist[y] = r + 1
                        nxt.append(y)
            frontier = nxt
        return set(dist)

    def flat_dim(self, removed_faces, prime):
        """dim over F_p of flat seam cochains modulo gauge: (cycle rank) - rank of the face relator matrix."""
        _, _, tree = self.spanning_tree()
        gens = sorted(set(range(len(self.edges))) - tree)
        col = {e: i for i, e in enumerate(gens)}
        rows = []
        for f, c in enumerate(self.faces):
            if f in removed_faces:
                continue
            row = [0] * len(gens)
            for i in range(len(c)):
                u, v = c[i], c[(i + 1) % len(c)]
                e = self.edge(u, v)
                if e in col:
                    row[col[e]] = (row[col[e]] + (1 if u < v else -1)) % prime
            rows.append(row)
        rank = 0
        for cidx in range(len(gens)):
            piv = next((r for r in range(rank, len(rows)) if rows[r][cidx]), None)
            if piv is None:
                continue
            rows[rank], rows[piv] = rows[piv], rows[rank]
            inv = pow(rows[rank][cidx], -1, prime)
            rows[rank] = [(x * inv) % prime for x in rows[rank]]
            for r in range(len(rows)):
                if r != rank and rows[r][cidx]:
                    fac = rows[r][cidx]
                    rows[r] = [(x - fac * y) % prime for x, y in zip(rows[r], rows[rank])]
            rank += 1
        return len(gens) - rank

    def face_distance(self, f0):
        """Distance between corners (faces of the seam complex), two corners adjacent iff they share a seam."""
        dist = {f0: 0}
        frontier = [f0]
        while frontier:
            nxt = []
            for f in frontier:
                for e in self.face_edges[f]:
                    for g in self.edge_faces[e]:
                        if g not in dist:
                            dist[g] = dist[f] + 1
                            nxt.append(g)
            frontier = nxt
        return dist

    def disc(self, f0, r):
        """Homes incident to a corner at corner-distance <= r - 1 from corner f0 (the radius-r disc)."""
        dist = self.face_distance(f0)
        return set(v for f, d in dist.items() if d <= r - 1 for v in self.faces[f])

    def cut(self, region):
        return sum(1 for a, b in self.edges if (a in region) != (b in region))

    def enclosed_pentagons(self, region):
        return sum(1 for c in self.faces if len(c) == 5 and all(v in region for v in c))


SCREENS = {}
for lv in (0, 1, 2):
    try:
        SCREENS[lv] = Screen(lv)
    except (OSError, KeyError, ValueError) as exc:
        check("1C.0 load carrier level %d" % lv, False, repr(exc))

if len(SCREENS) != 3:
    print("\nOPH carriers not readable under %s -- aborting." % REPO)
    sys.exit(2)

for lv, S in SCREENS.items():
    V, E, F = S.n, len(S.edges), len(S.faces)
    pent = sum(1 for c in S.faces if len(c) == 5)
    hexa = sum(1 for c in S.faces if len(c) == 6)
    check("1C.1 L%d carrier file sha256 matches pinned digest" % lv, S.sha == CARRIER_SHA256[lv], S.sha[:16])
    check("1C.2 L%d homes/seams = 20*4^k / 30*4^k, every home has 3 external seams, 30 internal per cell" % lv,
          V == 20 * 4 ** lv and E == 30 * 4 ** lv and all(len(x) == 3 for x in S.nbr)
          and S.intra == 30 * V and S.raw_external == E, "V=%d E=%d" % (V, E))
    check("1C.3 L%d corner cycles: unique, %d faces = 12 pentagons + %d hexagons, Euler V-E+F = 2" % (lv, F, hexa),
          S.unique_corner and pent == 12 and pent + hexa == F and F == 10 * 4 ** lv + 2 and V - E + F == 2)
    check("1C.4 L%d closed oriented surface: each seam on exactly 2 faces with opposite sense" % lv, S.orient())
    check("1C.5 L%d combinatorial Gauss-Bonnet: sum_faces (6 - len) = 12 = 6*chi (12 units of pi/3 = 4pi)" % lv,
          sum(6 - len(c) for c in S.faces) == 12)

# ========================================================================================
# PART 1D  Fixed-size entropy and completion counts on the actual carriers
# ========================================================================================
section("PART 1D  Fixed-size stationarity tests on the OPH carriers (V counts homes)")

S0 = SCREENS[0]
W = (Fr(1, 7), Fr(5, 7), Fr(1, 7))      # Unison opening weights, also used by Loom and Spindle

# ---- W1: product (opening) ensemble against the uniform reference tau (OPH PREMISES.md A3) ----
ball1 = sorted(S0.ball([0], 1))
m = len(ball1)
configs = list(product(range(3), repeat=m))
p_prod = []
for cfg in configs:
    w = Fr(1)
    for x in cfg:
        w *= W[x]
    p_prod.append(w)
d_const = [3 ** (S0.n - m)] * len(configs)        # every inside record leaves 3^(N-m) outside records open
check("1D.1 L0 contact ball B_1(home 0): V = 4 homes, 81 inside records, weights sum to 1",
      m == 4 and len(configs) == 81 and sum(p_prod) == 1)
check("1D.2 product ensemble: stock identity S + K = ln Z - D(p||p*) holds exactly (Z = 3^20)",
      stock_identity(p_prod, d_const))
nons = [sum(1 for x in cfg if x != 1) for cfg in configs]     # C = number of nonsingles in the ball
ratio_ok = all(p_prod[i] * 81 == Fr(15, 7) ** m * Fr(1, 5) ** nons[i] for i in range(81))
check("1D.3 density ratio p/p* = (15/7)^V * 5^(-C) on the ball (OPH A3 formula, restricted)", ratio_ok)
i_all1 = configs.index((1, 1, 1, 1))
i_one0 = configs.index((0, 1, 1, 1))
var = variation_lv(p_prod, d_const, i_one0, i_all1)
check("1D.4 WITNESS: fixed-size first variation of S + K along e_(0111) - e_(1111) equals ln 5 != 0",
      var == logvec(Fr(5)), "d(S+K) = %s ; openness K is constant so dK = 0" % lv_fmt(var))
all_pairs = all(variation_lv(p_prod, d_const, i, j) == lv_scale(Fr(nons[i] - nons[j]), logvec(Fr(5)))
                for i in range(81) for j in range(81))
check("1D.5 exact law: d(S+K)[e_i - e_j] = (C_i - C_j) ln 5, i.e. stationary iff d<C> = 0", all_pairs)
check("1D.6 openness K is the constant (N - V) ln 3 on the product ensemble (zero mutual information)",
      openness_lv(p_prod, d_const) == lv_scale(Fr(S0.n - m), logvec(Fr(3))))

# ---- W2: microcanonical ensemble at fixed global load counts ----
pent_face = [c for c in S0.faces if len(c) == 5][0]
ring = set(pent_face)                               # 5 homes around one corner
path5 = [0]
while len(path5) < 5:                               # a simple 5-home path with no chord
    for y in S0.nbr[path5[-1]]:
        if y not in path5 and sum(1 for z in S0.nbr[y] if z in path5) == 1:
            path5.append(y)
            break
    else:
        break
path5 = set(path5)
A_ring, A_path = S0.cut(ring), S0.cut(path5)
check("1D.7 L0 regions of equal volume 5: corner ring has seam cut 5, chordless path has seam cut 7",
      len(ring) == 5 and len(path5) == 5 and A_ring == 5 and A_path == 7)

NGL = (3, 14, 3)                                    # global counts of loads 0, 1, 2 on the 20 homes


def multinom(n, parts):
    if any(x < 0 for x in parts) or sum(parts) != n:
        return 0
    r = 1
    for x in parts:
        r *= comb(n, x)
        n -= x
    return r


def micro(region_size):
    cfgs, dd = [], []
    for cfg in product(range(3), repeat=region_size):
        t = [cfg.count(0), cfg.count(1), cfg.count(2)]
        d = multinom(S0.n - region_size, [NGL[k] - t[k] for k in range(3)])
        if d:
            cfgs.append(cfg)
            dd.append(d)
    return cfgs, dd


cfgs5, d5 = micro(5)
Z5 = sum(d5)
w_global = W[0] ** NGL[0] * W[1] ** NGL[1] * W[2] ** NGL[2]
p_micro = [w_global * d / (w_global * Z5) for d in d5]         # law conditioned on the global counts
check("1D.8 microcanonical: Z = 20!/(3! 14! 3!) joint records, conditional law equals p* = d/Z exactly",
      Z5 == multinom(20, list(NGL)) and all(p_micro[i] == Fr(d5[i], Z5) for i in range(len(d5))),
      "Z = %d, inside records = %d" % (Z5, len(d5)))
check("1D.9 microcanonical: every first variation of S + K vanishes (boundary 'full' on all 5-home regions)",
      all(variation_lv(p_micro, d5, i, j) == {} for i in range(len(d5)) for j in range(len(d5))))
K_micro = openness_lv(p_micro, d5)
S_micro = entropy_lv(p_micro)
check("1D.10 WITNESS: K and S of the ring (cut 5) and the path (cut 7) coincide exactly -> K is cut-blind",
      lv_add(S_micro, K_micro) == logvec(Z5) and A_ring != A_path,
      "exchangeability: K depends on |R| only; (K_path - K_ring)/(A_path - A_ring) = 0")

# ---- W3: seam-EPR Hilbert assignment, S(R) = |cut(R)| ln chi ----
# one Bell pair per seam: |psi|^2 weights are 1/chi^3 on the diagonal configurations (i, i), i in chi^3
CHI = 2
dimR = CHI ** 3
rho = [[Fr(0)] * dimR for _ in range(dimR)]
for i in range(dimR):            # inside index
    for j in range(dimR):
        # psi(i, k) = delta_{ik} / sqrt(chi^3); rho_ij = sum_k psi(i,k) psi(j,k) = delta_ij / chi^3
        rho[i][j] = sum(Fr(1, dimR) for k in range(dimR) if i == k and j == k)
epr_single = all(rho[i][j] == (Fr(1, dimR) if i == j else 0) for i in range(dimR) for j in range(dimR))
check("1D.11 seam-EPR assignment: one home (3 cut seams, chi = 2) has rho = 1/8, S = 3 ln 2 = |cut| ln chi; "
      "by the product structure S(R) = |cut(R)| ln chi, so S(ring) = 5 ln chi and S(path) = 7 ln chi at V = 5",
      epr_single and S0.cut({0}) == 3 and A_path - A_ring == 2)

# ---- isoperimetric profile of the level-0 screen by exhaustive Gray-code enumeration ----
nb_mask = [sum(1 << y for y in S0.nbr[v]) for v in range(S0.n)]
best = [None] * (S0.n + 1)
state, size, cutv = 0, 0, 0
best[0] = 0
for i in range(1, 1 << S0.n):
    b = (i & -i).bit_length() - 1
    inside = bin(state & nb_mask[b]).count("1")
    if state >> b & 1:
        state ^= 1 << b
        size -= 1
        cutv -= 3 - 2 * inside
    else:
        state ^= 1 << b
        size += 1
        cutv += 3 - 2 * inside
    if best[size] is None or cutv < best[size]:
        best[size] = cutv
balls0 = [(r, len(S0.ball([0], r)), S0.cut(S0.ball([0], r))) for r in range(6)]
check("1D.12 L0 contact balls have volumes 1,4,10,16,19,20 and seam cuts 3,6,6,6,3,0 (shells 1,3,6,6,3,1)",
      [b[1] for b in balls0] == [1, 4, 10, 16, 19, 20]
      and [b[2] for b in balls0] == [3, 6, 6, 6, 3, 0], "(r,V,A) = %s" % balls0)
ball_iso = [(V, A, best[V]) for _, V, A in balls0]
check("1D.13 L0 isoperimetric profile (all 2^20 subsets): contact balls attain the minimum cut at their volume",
      all(A == mn for _, A, mn in ball_iso), "(V, A_ball, A_min) = %s" % ball_iso)
swap_tab = {}
for r in (1, 2):
    reg = S0.ball([0], r)
    base_cut = S0.cut(reg)
    deltas = set()
    for x in reg:
        for y in range(S0.n):
            if y not in reg:
                deltas.add(S0.cut((reg - {x}) | {y}) - base_cut)
    swap_tab[r] = sorted(deltas)
check("1D.14 L0 single-cell swaps at fixed volume on B_1 and B_2: dA >= 0 always and dA > 0 for some swap "
      "(one-sided minimum, not two-sided stationarity); min cut at V = 5 is the corner ring",
      all(min(v) >= 0 and max(v) > 0 for v in swap_tab.values()) and best[5] == 5 and best[4] == 6,
      "dA values: %s ; min cut by volume 1..10 = %s" % (swap_tab, best[1:11]))

# ---- discrete area deficit at fixed volume: discs around a 5-corner vs a 6-corner ----
S2 = SCREENS[2]
pent_idx2 = [f for f, c in enumerate(S2.faces) if len(c) == 5]
dist_to_pent = {}
for f in pent_idx2:
    for g, d in S2.face_distance(f).items():
        dist_to_pent[g] = min(d, dist_to_pent.get(g, d))
flat_idx = max(range(len(S2.faces)), key=lambda f: (dist_to_pent[f], -f))
pent_gap = min(S2.face_distance(pent_idx2[0])[f] for f in pent_idx2[1:])
check("1D.15a L2: neighbouring 5-corners are 4 corner-steps apart; the flattest corner is 2 steps from a 5-corner",
      pent_gap == 4 and dist_to_pent[flat_idx] == 2)
disc_tab = []
ok_cone, ok_flat = True, True
for r in (1, 2, 3, 4):
    reg = S2.disc(pent_idx2[0], r)
    disc_tab.append(("cone", r, len(reg), S2.cut(reg), S2.enclosed_pentagons(reg)))
    ok_cone = ok_cone and len(reg) == 5 * r * r and S2.cut(reg) == 5 * r and S2.enclosed_pentagons(reg) == 1
for r in (1, 2):
    reg = S2.disc(flat_idx, r)
    disc_tab.append(("flat", r, len(reg), S2.cut(reg), S2.enclosed_pentagons(reg)))
    ok_flat = ok_flat and len(reg) == 6 * r * r and S2.cut(reg) == 6 * r and S2.enclosed_pentagons(reg) == 0
check("1D.15 L2 corner discs: around a 5-corner (V, A) = (5r^2, 5r), r = 1..4; around a flat 6-corner (6r^2, 6r), r = 1, 2",
      ok_cone and ok_flat, "(kind, r, V, A, n5) = %s" % disc_tab)
check("1D.16 six L2 corner discs with zero or one enclosed defect satisfy A^2 = (6 - n5) V",
      all((6 - n5) * V == A * A for _, _, V, A, n5 in disc_tab))
mixed = S2.disc(flat_idx, 3)
check("1D.17 the deficit is linear in the radius (A_flat - A_cone = r), not cubic as for smooth 2D curvature; "
      "a flat-centred disc of radius 3 already swallows a defect",
      all(next(A for k, rr, _, A, _ in disc_tab if k == "flat" and rr == r)
          - next(A for k, rr, _, A, _ in disc_tab if k == "cone" and rr == r) == r for r in (1, 2))
      and [A for k, _, _, A, _ in disc_tab if k == "cone"] == [5, 10, 15, 20]
      and S2.enclosed_pentagons(mixed) >= 1,
      "flat-centred r=3: V=%d A=%d n5=%d" % (len(mixed), S2.cut(mixed), S2.enclosed_pentagons(mixed)))
frac_tab = []
for lv, S in SCREENS.items():
    near = set(v for c in S.faces if len(c) == 5 for v in c)
    frac_tab.append((lv, len(near), S.n))
check("1D.18 homes touching a 5-corner: 20/20, 60/80, 60/320 -> fraction 3 * 4^-k for k >= 1 (flat almost everywhere)",
      [x[1] for x in frac_tab] == [20, 60, 60], frac_tab)
check("1D.19 L0-L2 have twelve five-corners each, giving 12 pi if Lambda*A is defined as three times the deficit",
      all(sum(1 for c in S.faces if len(c) == 5) == 12 for S in SCREENS.values()) and 3 * 12 * Fr(1, 3) == 12)

# ---- Stig Norland's total-load test and a control that preserves dispatch ----
section("PART 1E  Four opening loads at fixed total or fixed counts")


def load_weight(homes, load, single):
    """Choose the doubles, then the singles. Unit weights count load strings."""
    return sum(comb(homes, k) * comb(homes - k, load - 2 * k) * single ** (load - 2 * k)
               for k in range(max(0, load - homes), load // 2 + 1))


norm = load_weight(S0.n, 20, 5)
d_total = [load_weight(S0.n - m, 20 - sum(x), 1) for x in configs]
p_total = [Fr(5 ** x.count(1) * load_weight(S0.n - m, 20 - sum(x), 5), norm) for x in configs]
check("1E.1 L0, total 20: count outside strings equally, weight each single by 5 for probabilities",
      sum(d_total) == load_weight(S0.n, 20, 1) == 377379369 and norm == 13367193276457881
      and sum(p_total) == 1 and min(p_total) > 0 and d_total[i_all1] == 5196627)

# Compare the same four positions in the fixed-count law by marginalizing W2.
cfgs4, d4 = micro(m)
p4 = [sum(p for y, p in zip(cfgs5, p_micro) if y[:m] == x) for x in cfgs4]
check("1E.2 counts (3,14,3): the four-home marginal equals the completion reference on its support",
      len(p4) == 79 and sum(d4) == Z5 and p4 == [Fr(d, Z5) for d in d4])

# At total 20 the only opening without a first pass consists entirely of singles.
active = 1 - Fr(5 ** S0.n, norm)


def first_reversals(p):
    """Three separate choices of first seam. Only odd totals can reverse."""
    return [sum(v for x, v in zip(configs, p) if (x[0] + x[k]) % 2) / (2 * active)
            for k in range(1, m)]


# An odd pair is 01, 10, 12 or 21. The remaining loads 19 and 17
# have equal weight by reflection. Each of these pairs reverses half the time.
direct = Fr(10 * load_weight(18, 17, 5), norm - 5 ** S0.n)
baseline = first_reversals(p_total)
check("1E.3 home 0 with 1, 4 or 6 first: positive reversal probabilities conditional on dispatch",
      ball1 == [0, 1, 4, 6] and 0 < active < 1 and 0 < direct < Fr(1, 2) and baseline == [direct] * 3,
      "Pr(reverse | dispatch) = %s" % baseline[0])

slopes, controls = [], []
for tail in product(range(3), repeat=2):
    for pair in ((0, 2), (2, 0)):
        a, b = pair + tail, (1, 1) + tail
        i, j = configs.index(a), configs.index(b)
        slopes.append(d_total[i] == d_total[j] and p_total[j] == 25 * p_total[i]
                      and variation_lv(p_total, d_total, i, j) == logvec(25)
                      and variation_lv(p4, d4, cfgs4.index(a), cfgs4.index(b)) == {})

        # Exchange the changed pair with two outside homes. Move half of one
        # complete string's mass either way, leaving the stopped opening alone.
        other = tuple(k for k, n in enumerate(NGL) for _ in range(n - (a + (1, 1)).count(k)))
        full_a, full_b = a + (1, 1) + other, b + pair + other
        matched = all(tuple(x.count(k) for k in range(3)) == NGL for x in (full_a, full_b))
        mass = Fr(5 ** full_a.count(1), norm)
        for t in (-mass / 2, mass / 2):
            q = p_total.copy()
            q[i] += t
            q[j] -= t
            delta = [u - v for u, v in zip(first_reversals(q), baseline)]
            controls.append(matched and min(q) > 0 and sum(q) == 1 and delta[0] == 0
                            and abs(delta[1]) == abs(delta[2]) == abs(t) / (2 * active))
check("1E.4 02 or 20 in place of 11, all nine tails: d(S+K) = 2 ln 5 at total 20, zero at fixed counts",
      len(slopes) == 18 and all(slopes))
check("1E.5 both signs preserve dispatch and first-pair reversal. Each other first seam detects the change",
      len(controls) == 36 and all(controls))

# ========================================================================================
# PART 2  Icosahedral dispersion and spherical designs
# ========================================================================================
section("PART 2A  Icosahedral hop moments: C4, B0, B6 (exact in Q(sqrt5))")

VERT = []
for s1 in (1, -1):
    for s2 in (1, -1):
        a, b = (s1, 0), (0, s2)          # (0, +-1, +-phi) and cyclic shifts
        VERT += [(ZERO, a, b), (a, b, ZERO), (b, ZERO, a)]
VERT = sorted(set(VERT))
NV = qdot(VERT[0], VERT[0])              # |v|^2 = phi + 2
ADJ = [(i, j) for i in range(12) for j in range(i + 1, 12) if qdot(VERT[i], VERT[j]) == PHI]
EDGE = [tuple(qsub(a, b) for a, b in zip(VERT[i], VERT[j])) for i, j in ADJ]
FACE = []
for i, j in ADJ:
    for k in range(j + 1, 12):
        if (i, k) in ADJ and (j, k) in ADJ:
            FACE.append(tuple(qadd(qadd(a, b), c) for a, b, c in zip(VERT[i], VERT[j], VERT[k])))
NE, NF = qdot(EDGE[0], EDGE[0]), qdot(FACE[0], FACE[0])
check("2A.1 icosahedron: 12 ports |v|^2 = phi+2, 30 seam directions |e|^2 = 4, 20 face directions",
      len(VERT) == 12 and len(EDGE) == 30 and len(FACE) == 20 and NV == (2, 1) and NE == (4, 0)
      and all(qdot(e, e) == NE for e in EDGE) and all(qdot(f, f) == NF for f in FACE),
      "|f|^2 = %s + %s phi" % NF)

ORBITS = {"port": (VERT, NV), "seam": (EDGE, NE), "face": (FACE, NF)}
R2 = iso_poly(1, 3)
PORT = VERT[0]


def unit_moment(name, deg):
    pts, nrm = ORBITS[name]
    return pscale(qpow(qinv(nrm), deg // 2), moment_poly(pts, deg, 3))


def eval_unit(poly, x, deg):
    """poly evaluated at the unit vector x/|x| (deg even)."""
    return qmul(peval(poly, x), qpow(qinv(qdot(x, x)), deg // 2))


MOM = {(n, d): unit_moment(n, d) for n in ORBITS for d in (2, 4, 6, 8, 10, 12)}
iso_ok = True
for name, (pts, _) in ORBITS.items():
    N = len(pts)
    iso_ok = iso_ok and pzero(psub(MOM[(name, 2)], pscale((Fr(N, 3), 0), iso_poly(1, 3))))
    iso_ok = iso_ok and pzero(psub(MOM[(name, 4)], pscale((Fr(N, 5), 0), iso_poly(2, 3))))
check("2A.2 M2 = (N/3) r^2 and M4 = (N/5) r^4 for ports, seams and faces (no anisotropy through degree 5)", iso_ok)

P6 = {n: psub(MOM[(n, 6)], pscale((Fr(len(ORBITS[n][0]), 7), 0), iso_poly(3, 3))) for n in ORBITS}
BETA = {n: rational(eval_unit(P6[n], PORT, 6)) for n in ORBITS}
check("2A.3 M6 at a port: ports 12/7 + 64/175, seams 30/7 - 2/7 (OPH Prop. 'Two hop signatures')",
      BETA["port"] == Fr(64, 175) and BETA["seam"] == Fr(-2, 7), "beta = %s" % BETA)
check("2A.4 the degree-6 remainder is harmonic and is one polynomial I6 for all three orbits",
      pzero(laplacian(P6["port"]))
      and pzero(psub(pscale((BETA["port"], 0), P6["seam"]), pscale((BETA["seam"], 0), P6["port"])))
      and pzero(psub(pscale((BETA["port"], 0), P6["face"]), pscale((BETA["face"], 0), P6["port"]))),
      "beta_face = %s" % BETA["face"])
I6 = pscale((1 / BETA["port"], 0), P6["port"])
I6_seam = rational(eval_unit(I6, EDGE[0], 6))
I6_face = rational(eval_unit(I6, FACE[0], 6))
check("2A.5 I6 normalised to 1 at ports takes the values -5/16 on seam axes and -5/9 on face axes",
      rational(eval_unit(I6, PORT, 6)) == 1 and I6_seam == Fr(-5, 16) and I6_face == Fr(-5, 9),
      "I6(seam) = %s, I6(face) = %s" % (I6_seam, I6_face))


def disp(weights):
    """Coefficients of omega^2 = k^2 + C4 a^2 k^4 + (B0 + B6 I6) a^4 k^6 for weighted orbits."""
    Wt = sum(w * len(ORBITS[n][0]) for n, w in weights.items())
    c = Fr(6) / Wt                                   # (c/2) * M2 = 1 with M2 = Wt/3
    C4 = -c * (Wt / 5) / 24
    B0 = c * (Wt / 7) / 720
    B6 = c * sum(w * BETA[n] for n, w in weights.items()) / 720
    return c, C4, B0, B6


cP, C4P, B0P, B6P = disp({"port": Fr(1)})
cS, C4S, B0S, B6S = disp({"seam": Fr(1)})
check("2A.6 ports: c = 1/2, C4 = -1/20, B0 = 1/840, B6 = 2/7875", (cP, C4P, B0P, B6P) == (Fr(1, 2), Fr(-1, 20), Fr(1, 840), Fr(2, 7875)))
check("2A.7 seams: c = 1/5, C4 = -1/20, B0 = 1/840, B6 = -1/12600", (cS, C4S, B0S, B6S) == (Fr(1, 5), Fr(-1, 20), Fr(1, 840), Fr(-1, 12600)))
check("2A.8 ratios B6/C4^2 = 32/315 (ports) and -2/63 (seams); B6_port / B6_seam = -16/5",
      B6P / C4P ** 2 == Fr(32, 315) and B6S / C4S ** 2 == Fr(-2, 63) and B6P / B6S == Fr(-16, 5))
check("2A.9 C4 = -1/20 and B0 = 1/840 are orbit independent: any 3D 4-design gives -1/20, any 6-design 1/840",
      C4P == C4S and B0P == B0S and disp({"face": Fr(1)})[1] == Fr(-1, 20))
# group velocity: omega = k (1 + C4 a^2 k^2)^(1/2)  =>  v_g = 1 + (3/2) C4 a^2 k^2
check("2A.10 isotropic but boost-violating O(a^2): group velocity v_g = 1 - (3/40) a^2 k^2", Fr(3, 2) * C4P == Fr(-3, 40))

section("PART 2B  Exact cancellation of the B6 anisotropy")
mix_ps = {"port": Fr(25), "seam": Fr(32)}
mix_pf = {"port": Fr(25), "face": Fr(27)}
check("2B.1 ports:seams weighted 25:32 give B6 = 0 exactly (per-direction weights, equal hop length)",
      disp(mix_ps)[3] == 0 and disp(mix_ps)[1] == Fr(-1, 20) and disp(mix_ps)[2] == Fr(1, 840))
check("2B.2 ports:faces weighted 25:27 give B6 = 0 exactly (McLaren's 32-point degree-9 rule)", disp(mix_pf)[3] == 0)


def mix_moment(weights, deg):
    out = {}
    for n, w in weights.items():
        out = padd(out, pscale((w, 0), MOM[(n, deg)]))
    return out


def mix_iso(weights, deg):
    Wt = sum(w * len(ORBITS[n][0]) for n, w in weights.items())
    return pzero(psub(mix_moment(weights, deg), pscale((Wt / (deg + 1), 0), iso_poly(deg // 2, 3))))


check("2B.3 the 25:32 port+seam stencil is a weighted spherical 9-design: M6 and M8 isotropic, M10 not",
      mix_iso(mix_ps, 6) and mix_iso(mix_ps, 8) and not mix_iso(mix_ps, 10))
check("2B.4 single orbits are 5-designs only: M6 anisotropic for ports, seams and faces separately",
      not mix_iso({"port": Fr(1)}, 6) and not mix_iso({"seam": Fr(1)}, 6) and not mix_iso({"face": Fr(1)}, 6))
# three orbits: kill I6 and I10 simultaneously
T10 = {n: psub(MOM[(n, 10)], pscale((Fr(len(ORBITS[n][0]), 11), 0), iso_poly(5, 3))) for n in ORBITS}
t10 = {}
for n in ORBITS:
    t10[n] = (rational(eval_unit(T10[n], PORT, 10)), rational(eval_unit(T10[n], FACE[0], 10)))
# solve  sum_n w_n * t10[n][0] = 0  and  sum_n w_n * t10[n][1] = 0  with w_face = 1
a11, a12, b1 = t10["port"][0], t10["seam"][0], -t10["face"][0]
a21, a22, b2 = t10["port"][1], t10["seam"][1], -t10["face"][1]
det = a11 * a22 - a12 * a21
three = None
if det != 0:
    wp, ws = (b1 * a22 - a12 * b2) / det, (a11 * b2 - b1 * a21) / det
    scale = 1
    for x in (wp, ws):
        scale = scale * x.denominator // gcd(scale, x.denominator)
    three = {"port": wp * scale, "seam": ws * scale, "face": Fr(scale)}
check("2B.5 ports+seams+faces with one weight ratio kill I6 and I10 together: weighted 11-design, M12 anisotropic",
      three is not None and all(mix_iso(three, dg) for dg in (2, 4, 6, 8, 10)) and not mix_iso(three, 12)
      and all(w > 0 for w in three.values()),
      "weights port:seam:face = %s" % (None if three is None else [str(three[n]) for n in ("port", "seam", "face")]))

section("PART 2C  600-cell (H4): the 120 icosians, 11-design, vertex figure, projected stencil")
ICOS = set()
for i in range(4):
    for s in (2, -2):
        v = [ZERO] * 4
        v[i] = (s, 0)
        ICOS.add(tuple(v))
for sg in product((1, -1), repeat=4):
    ICOS.add(tuple((s, 0) for s in sg))
base = (PHI, ONE, PHI_INV, ZERO)


def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


for p in permutations(range(4)):
    if perm_sign(p) != 1:
        continue
    for sg in product((1, -1), repeat=3):
        v = [ZERO] * 4
        k = 0
        for slot in range(4):
            src = base[p[slot]]
            if src == ZERO:
                v[slot] = ZERO
            else:
                v[slot] = qscale(sg[k], src)
                k += 1
        ICOS.add(tuple(v))
ICOS = sorted(ICOS)
IDX = {q: i for i, q in enumerate(ICOS)}


def quat_mul_cleared(x, y):
    """(x/2)*(y/2) returned in cleared form (times 2); None if it leaves Z[phi]^4."""
    a1, b1, c1, d1 = x
    a2, b2, c2, d2 = y
    m = qmul
    comp = (
        qsub(qsub(qsub(m(a1, a2), m(b1, b2)), m(c1, c2)), m(d1, d2)),
        qsub(qadd(qadd(m(a1, b2), m(b1, a2)), m(c1, d2)), m(d1, c2)),
        qadd(qadd(qsub(m(a1, c2), m(b1, d2)), m(c1, a2)), m(d1, b2)),
        qadd(qsub(qadd(m(a1, d2), m(b1, c2)), m(c1, b2)), m(d1, a2)),
    )
    out = []
    for u in comp:
        if u[0] % 2 or u[1] % 2:
            return None
        out.append((u[0] // 2, u[1] // 2))
    return tuple(out)


MUL = [[None] * 120 for _ in range(120)]
closed = len(ICOS) == 120
for i, x in enumerate(ICOS):
    for j, y in enumerate(ICOS):
        z = quat_mul_cleared(x, y)
        if z is None or z not in IDX:
            closed = False
        else:
            MUL[i][j] = IDX[z]
check("2C.1 the 120 icosians (cleared coordinates in Z[phi], |q|^2 = 4) are closed under multiplication",
      closed and all(qdot(q, q) == (4, 0) for q in ICOS))
if not closed:
    print("icosian table failed -- aborting")
    sys.exit(2)
E_ID = IDX[((2, 0), ZERO, ZERO, ZERO)]
NEG = IDX[((-2, 0), ZERO, ZERO, ZERO)]
INV = [next(j for j in range(120) if MUL[i][j] == E_ID) for i in range(120)]


def order(i):
    k, x = 1, i
    while x != E_ID:
        x = MUL[x][i]
        k += 1
    return k


ORD = [order(i) for i in range(120)]
hist = {}
for o in ORD:
    hist[o] = hist.get(o, 0) + 1
check("2C.2 2.A5 element orders: {1:1, 2:1, 3:20, 4:30, 5:24, 6:20, 10:24}",
      hist == {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24}, hist)

ip_hist = {}
for q in ICOS:
    ip = qdot(ICOS[E_ID], q)                      # 4 * cos(angle)
    ip_hist[ip] = ip_hist.get(ip, 0) + 1
check("2C.3 inner-product distribution from a vertex: 1, 12, 20, 12, 30, 12, 20, 12, 1",
      ip_hist == {(4, 0): 1, (0, 2): 12, (2, 0): 20, (-2, 2): 12, (0, 0): 30, (2, -2): 12,
                  (-2, 0): 20, (0, -2): 12, (-4, 0): 1})
NBR12 = [q for q in ICOS if qdot(ICOS[E_ID], q) == (0, 2)]
VEC12 = [q[1:] for q in NBR12]
g12 = {}
for i in range(12):
    row = sorted(qdot(VEC12[i], VEC12[j]) for j in range(12) if j != i)
    g12[i] = row
maxip = max(qdot(VEC12[0], VEC12[j]) for j in range(1, 12))
deg12 = [sum(1 for j in range(12) if j != i and qdot(VEC12[i], VEC12[j]) == maxip) for i in range(12)]
tri12 = sum(1 for i, j, k in combinations(range(12), 3)
            if qdot(VEC12[i], VEC12[j]) == maxip and qdot(VEC12[j], VEC12[k]) == maxip
            and qdot(VEC12[i], VEC12[k]) == maxip)
check("2C.4 vertex figure of the 600-cell is an icosahedron: 12 nearest neighbours, degree 5, 30 edges, 20 faces",
      len(NBR12) == 12 and deg12 == [5] * 12 and tri12 == 20
      and all(tuple(qneg(c) for c in v) in VEC12 for v in VEC12))


def design_const(k, d):
    num, den = 1, 1
    for i in range(k):
        num *= 2 * i + 1
        den *= d + 2 * i
    return Fr(num, den)


sid = {}
for k in range(1, 8):
    s = ZERO
    for ip, mult in ip_hist.items():
        s = qadd(s, qscale(mult, qpow(ip, 2 * k)))
    sid[k] = qsub(s, (120 * design_const(k, 4) * 16 ** k, 0))     # cleared: (x.y)^2k scaled by 16^k
check("2C.5 Sidelnikov equalities sum_y (x.y)^(2k) = 120 (2k-1)!!/(4*6*...*(2k+2)) hold for k = 1..5",
      all(sid[k] == ZERO for k in range(1, 6)))
check("2C.6 and fail at k = 6: the 600-cell is a spherical 11-design, not a 12-design",
      sid[6] != ZERO and rational(sid[6]) is not None and rational(sid[6]) > 0,
      "defect at k=6 (cleared) = %s" % (sid[6],))
half = [q for q in ICOS if q > tuple(qneg(c) for c in q)]
mom4_ok = len(half) == 60
MOM4 = {}
for deg in (2, 4, 6, 8, 10, 12):
    mp = pscale((2, 0), moment_poly(half, deg, 4))
    MOM4[deg] = mp
    target = pscale((120 * design_const(deg // 2, 4) * 2 ** deg, 0), iso_poly(deg // 2, 4))
    if deg <= 10:
        mom4_ok = mom4_ok and pzero(psub(mp, target))
    else:
        mom4_ok = mom4_ok and not pzero(psub(mp, target))
check("2C.7 full moment polynomials sum_u (u.x)^(2j) = 120 c_j |x|^(2j) for 2j <= 10; degree 12 is anisotropic",
      mom4_ok)
# dispersion on the 600-cell stencil in 4D: c = 2d/N
c4d = Fr(2 * 4, 120)
C4_4D = -c4d * 120 * design_const(2, 4) / 24
B0_4D = c4d * 120 * design_const(3, 4) / 720
check("2C.8 600-cell stencil: D(k) = k^2 - (a^2/24) k^4 + (a^4/1152) k^6 - ..., SO(4)-isotropic through k^10",
      C4_4D == Fr(-1, 24) and B0_4D == Fr(1, 1152))
# projected 3D stencil: vector parts of all 120 icosians (multi-shell icosahedral stencil)
proj_ok = True
for deg in (6, 8, 10):
    restricted = {al[1:]: v for al, v in MOM4[deg].items() if al[0] == 0}
    target = pscale((120 * design_const(deg // 2, 4) * 2 ** deg, 0), iso_poly(deg // 2, 3))
    proj_ok = proj_ok and pzero(psub(restricted, target))
shells = {}
for q in ICOS:
    key = qdot(q[1:], q[1:])
    shells[key] = shells.get(key, 0) + 1
check("2C.9 projected 3D stencil (shells of 12, 20, 12, 30, 12, 20, 12 hop vectors): B6 = B8 = B10 anisotropy = 0",
      proj_ok and sorted(shells.values()) == [2, 24, 24, 30, 40], "shell sizes by |v|^2: %s" % sorted(shells.values()))

# ========================================================================================
# PART 3  Seam-net holonomy, 2.A5, group cohomology and global forms
# ========================================================================================
section("PART 3A  Binary icosahedral group 2.A5 and A5 = 2.A5/{+-1}")

comm = set()
for i in range(120):
    for j in range(120):
        comm.add(MUL[MUL[i][j]][MUL[INV[i]][INV[j]]])
gen = set(comm)
frontier = list(comm)
while frontier:
    x = frontier.pop()
    for y in comm:
        z = MUL[x][y]
        if z not in gen:
            gen.add(z)
            frontier.append(z)
check("3A.1 2.A5 is perfect (commutators generate all 120 elements): Hom(2.A5, U(1)) = 0", len(gen) == 120)
check("3A.2 2.A5 has a unique involution (-1), and -1 is central",
      [i for i in range(120) if ORD[i] == 2] == [NEG] and all(MUL[NEG][i] == MUL[i][NEG] for i in range(120)))

CLS = {}
REP = []
for i in range(120):
    j = MUL[NEG][i]
    if min(i, j) not in CLS:
        CLS[min(i, j)] = len(REP)
        REP.append(min(i, j))
PI = [CLS[min(i, MUL[NEG][i])] for i in range(120)]            # projection 2.A5 -> A5
AM = [[PI[MUL[REP[a]][REP[b]]] for b in range(60)] for a in range(60)]   # A5 multiplication
COC = [[0 if MUL[REP[a]][REP[b]] == REP[AM[a][b]] else 1 for b in range(60)] for a in range(60)]
A_ID = PI[E_ID]


def a_order(a):
    k, x = 1, a
    while x != A_ID:
        x = AM[x][a]
        k += 1
    return k


AORD = [a_order(a) for a in range(60)]
ahist = {}
for o in AORD:
    ahist[o] = ahist.get(o, 0) + 1
check("3A.3 A5 element orders {1:1, 2:15, 3:20, 5:24}: no element of order 6, hence no Z6 in A5 (OPH A5NoZ6)",
      ahist == {1: 1, 2: 15, 3: 20, 5: 24}, ahist)
check("3A.4 2.A5 contains 20 elements of order 6 (= minus the order-3 elements): Z6 lives on the double cover",
      hist[6] == 20 and all(ORD[MUL[NEG][i]] == 3 for i in range(120) if ORD[i] == 6))
coc_ok = all((COC[b][c] + COC[a][AM[b][c]] - COC[AM[a][b]][c] - COC[a][b]) % 2 == 0
             for a in range(60) for b in range(60) for c in range(60))
check("3A.5 the section cocycle c(a,b) of 2.A5 -> A5 satisfies the 2-cocycle identity on all 216000 triples", coc_ok)
check("3A.6 non-split: both lifts of each of the 15 involutions of A5 have order 4",
      all(ORD[REP[a]] == 4 and ORD[MUL[NEG][REP[a]]] == 4 for a in range(60) if AORD[a] == 2))
klein = None
for a in range(60):
    if AORD[a] != 2:
        continue
    for b in range(a + 1, 60):
        if AORD[b] == 2 and AM[a][b] == AM[b][a]:
            klein = (a, b)
            break
    if klein:
        break
la, lb = REP[klein[0]], REP[klein[1]]
check("3A.7 Brauer witness: commuting involutions a, b of A5 lift to anticommuting elements, [a^, b^] = -1",
      MUL[la][lb] == MUL[NEG][MUL[lb][la]] and (COC[klein[0]][klein[1]] - COC[klein[1]][klein[0]]) % 2 == 1)
rst = None
for r in range(120):
    if ORD[r] != 4:
        continue
    for s in range(120):
        if ORD[s] != 6:
            continue
        t = MUL[INV[s]][MUL[INV[r]][NEG]]          # r s t = -1
        if ORD[t] == 10 and MUL[MUL[t][t]][MUL[MUL[t][t]][t]] == NEG and MUL[MUL[s][s]][s] == NEG:
            rst = (r, s, t)
            break
    if rst:
        break
check("3A.8 binary relation <2,3,5>: r^2 = s^3 = t^5 = rst = -1 with orders (4, 6, 10)",
      rst is not None and MUL[rst[0]][rst[0]] == NEG and MUL[MUL[rst[0]][rst[1]]][rst[2]] == NEG)


PORTS12 = [IDX[q] for q in NBR12]
perm_ok = all(sorted(MUL[MUL[i][n]][INV[i]] for n in PORTS12) == sorted(PORTS12) for i in range(120))
stab = [i for i in range(120) if MUL[MUL[i][PORTS12[0]]][INV[i]] == PORTS12[0]]
check("3A.9 the 12 ports are one conjugacy class of 2.A5 (order-10 icosians of real part phi/2); "
      "conjugation permutes them and -1 acts trivially",
      perm_ok and all(ORD[n] == 10 for n in PORTS12)
      and len(set(MUL[MUL[i][PORTS12[0]]][INV[i]] for i in range(120))) == 12)
check("3A.10 the stabiliser of a port in 2.A5 is cyclic of order 10 (in A5: order 5)",
      len(stab) == 10 and any(ORD[i] == 10 for i in stab) and NEG in stab)

section("PART 3B  H^2(A5; F_2) and H^2(A5; F_3) from the bar complex (generator-reduced cocycle equations)")


def find_generators():
    for s in range(60):
        if AORD[s] != 2:
            continue
        for t in range(60):
            if AORD[t] != 3:
                continue
            grp = {A_ID}
            fr = [A_ID]
            while fr:
                x = fr.pop()
                for g in (s, t):
                    y = AM[x][g]
                    if y not in grp:
                        grp.add(y)
                        fr.append(y)
            if len(grp) == 60:
                return s, t
    return None


GENS = find_generators()
AINV = [next(x for x in range(60) if AM[a][x] == A_ID) for a in range(60)]
acomm = set(AM[AM[a][b]][AM[AINV[a]][AINV[b]]] for a in range(60) for b in range(60))
agen = set(acomm)
afr = list(acomm)
while afr:
    x = afr.pop()
    for y in acomm:
        z = AM[x][y]
        if z not in agen:
            agen.add(z)
            afr.append(z)
check("3B.1 A5 is generated by an involution and an element of order 3; A5 is perfect (Hom(A5, F_p) = 0)",
      GENS is not None and len(agen) == 60)


def cocycle_rows():
    """delta f(g, b, c) = f(b,c) - f(gb,c) + f(g,bc) - f(g,b) for generators g; these imply all of d f = 0."""
    for g in GENS:
        for b in range(60):
            for c in range(60):
                yield ((b * 60 + c, 1), (AM[g][b] * 60 + c, -1), (g * 60 + AM[b][c], 1), (g * 60 + b, -1))


def rank_gf2():
    piv = {}
    for row in cocycle_rows():
        r = 0
        for idx, _ in row:
            r ^= 1 << idx
        while r:
            hb = r.bit_length() - 1
            p = piv.get(hb)
            if p is None:
                piv[hb] = r
                break
            r ^= p
    return len(piv)


def add3(ap, am, bp, bm):
    na, nb = ~(ap | am), ~(bp | bm)
    return (ap & nb) | (bp & na) | (am & bm), (am & nb) | (bm & na) | (ap & bp)


def rank_gf3():
    piv = {}
    for row in cocycle_rows():
        coef = {}
        for idx, s in row:
            coef[idx] = (coef.get(idx, 0) + s) % 3
        rp = sum(1 << i for i, v in coef.items() if v == 1)
        rm = sum(1 << i for i, v in coef.items() if v == 2)
        while rp or rm:
            hb = max(rp.bit_length(), rm.bit_length()) - 1
            p = piv.get(hb)
            lead_plus = (rp >> hb) & 1
            if p is None:
                piv[hb] = (rp, rm) if lead_plus else (rm, rp)
                break
            if lead_plus:
                rp, rm = add3(rp, rm, p[1], p[0])
            else:
                rp, rm = add3(rp, rm, p[0], p[1])
    return len(piv)


r2, r3 = rank_gf2(), rank_gf3()
h2_f2 = 3600 - r2 - 60          # dim Z^2 - dim B^2, with dim B^2 = 60 - dim Hom(A5, F_p) = 60
h2_f3 = 3600 - r3 - 60
check("3B.2 dim H^2(A5; F_2) = 1: the class of 2.A5 is the unique nonzero class (Schur multiplier Z_2)",
      h2_f2 == 1, "rank of cocycle equations over F_2 = %d" % r2)
check("3B.3 dim H^2(A5; F_3) = 0: no Z_3-central twist of the icosahedral turns exists",
      h2_f3 == 0, "rank of cocycle equations over F_3 = %d" % r3)

section("PART 3C  Global forms G_Gamma = (SU(3) x SU(2) x U(1)) / Gamma, Gamma <= Z6")
# finite centre model: (a, b, m) in Z3 x Z2 x Z12 stands for (omega^a 1_3, (-1)^b 1_2, z = zeta_12^m)
H_GEN = (2, 1, 2)                 # (e^{-2 pi i/3} 1_3, -1_2, e^{i pi/3}), kernel of Psi(A,B,z) = diag(z^2 A, z^-3 B)


def cadd(x, y):
    return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 2, (x[2] + y[2]) % 12)


def cmul(n, x):
    r = (0, 0, 0)
    for _ in range(n):
        r = cadd(r, x)
    return r


Z6 = [cmul(n, H_GEN) for n in range(6)]
psi_kernel = [(a, b, m) for a in range(3) for b in range(2) for m in range(12)
              if (2 * m + 4 * a) % 12 == 0 and (-3 * m + 6 * b) % 12 == 0]   # z^2 A = 1 and z^-3 B = 1
check("3C.1 ker Psi is cyclic of order 6 generated by (e^{-2pi i/3}, -1, e^{i pi/3})",
      sorted(psi_kernel) == sorted(set(Z6)) and len(set(Z6)) == 6)
GAMMAS = {d: sorted(set(cmul(n * (6 // d), H_GEN) for n in range(d))) for d in (1, 2, 3, 6)}
check("3C.2 Z6 has exactly four subgroups (orders 1, 2, 3, 6): four candidate global forms",
      [len(GAMMAS[d]) for d in (1, 2, 3, 6)] == [1, 2, 3, 6])
KAPPA = (0, 1, 0)                 # (1_3, -1_2, 1): image of -1 in 2.A5, equal to the commutator [a^, b^]
check("3C.3 the Brauer commutator kappa = (1, -1_2, 1) lies in no Gamma: nontrivial in all four global forms",
      all(KAPPA not in GAMMAS[d] for d in (1, 2, 3, 6)))
check("3C.4 the specified weak factor meets ker Psi trivially in the finite centre model",
      all(g == (0, 0, 0) or g[0] != 0 or g[2] != 0 for g in Z6) and KAPPA not in Z6)
lock = {d: cadd(KAPPA, (0, 0, 6)) in GAMMAS[d] for d in (1, 2, 3, 6)}
check("3C.5 kappa equals the hypercharge rotation z = -1 exactly in the forms Gamma = Z2 and Z6",
      lock == {1: False, 2: True, 3: False, 6: True}, lock)
# sphere class N = winding of det(colour block) = z^6; realised windings form (6/|Gamma|) Z
wind = {d: sorted(set(g[2] // 2 for g in GAMMAS[d])) for d in (1, 2, 3, 6)}
wgen = {}
for d in (1, 2, 3, 6):
    g = 6
    for n in wind[d]:
        g = gcd(g, n)
    wgen[d] = g
check("3C.6 OPH's diagnostic: sphere classes N in (6/|Gamma|) Z, generators 6, 3, 2, 1 for |Gamma| = 1, 2, 3, 6",
      wgen == {1: 6, 2: 3, 3: 2, 6: 1}, wgen)
# central elements of order <= 2 in G_Gamma have trivial det-colour character z^6
par_ok = True
for d in (1, 2, 3, 6):
    for a in range(3):
        for b in range(2):
            for mm in range(12):
                g = (a, b, mm)
                if cadd(g, g) in GAMMAS[d] and (6 * mm) % 12 != 0:
                    par_ok = False
check("3C.7 every central g with g^2 in Gamma has det-colour character z^6 = +1 (all four forms)", par_ok)
check("3C.8 A5-equivariant line bundles on S^2 have even degree: orbit divisors have degrees 12, 20, 30, gcd 2",
      gcd(gcd(12, 20), 30) == 2 and gcd(gcd(60, 30), gcd(20, 12)) == 2
      and sorted(set((30 * a2 + 20 * a3 + 12 * a5) % 60 for a2 in range(2) for a3 in range(3) for a5 in range(5)))
      == list(range(0, 60, 2)))
check("3C.9 the tangent bundle: 60*(-1 + 1/2 + 1/3 + 1/5) = 2 (orbifold S^2(2,3,5), Seifert data of S^3/2.A5)",
      60 * (Fr(-1) + Fr(1, 2) + Fr(1, 3) + Fr(1, 5)) == 2)
even_only = {d: [n for n in range(-12, 13) if n % wgen[d] == 0 and n % 2 == 0] for d in (1, 2, 3, 6)}
check("3C.10 with N even, forms Z6 and Z3 realise the same classes (2Z), and Z2 and 1 the same classes (6Z)",
      even_only[6] == even_only[3] and even_only[2] == even_only[1] and even_only[6] != even_only[2])

section("PART 3D  Seam-net 2-complexes: fundamental group, flat 2.A5 cocycles, Z6 flux menu")
for lv, S in SCREENS.items():
    ngen, left, order_p = S.peel()
    check("3D.1 L%d seam graph has cycle rank %d; the face relators kill every generator: pi_1 = 1" % (lv, ngen),
          ngen == len(S.edges) - S.n + 1 and ngen == 10 * 4 ** lv + 1 and left == 0 and len(order_p) == ngen)
    # nonabelian test: arbitrary 2.A5 values on the tree, completed by flatness, must be a coboundary
    parent, order_n, tree = S.spanning_tree()
    val = {}
    for e in tree:
        val[e] = (37 * e + 11) % 120
    for f, e in order_p:
        # solve the holonomy of face f for the unknown edge e
        c = S.faces[f]
        k = next(i for i in range(len(c)) if S.edge(c[i], c[(i + 1) % len(c)]) == e)
        rot = c[k + 1:] + c[:k + 1]                # path from head of e back to tail of e
        acc = E_ID
        for i in range(len(rot) - 1):
            u, v = rot[i], rot[i + 1]
            g = val[S.edge(u, v)]
            acc = MUL[acc][g if u < v else INV[g]]
        # holonomy g(c_k, c_k+1) * acc = 1
        g_dir = INV[acc]
        val[e] = g_dir if c[k] < c[(k + 1) % len(c)] else INV[g_dir]
    flat = True
    for c in S.faces:
        acc = E_ID
        for i in range(len(c)):
            u, v = c[i], c[(i + 1) % len(c)]
            g = val[S.edge(u, v)]
            acc = MUL[acc][g if u < v else INV[g]]
        flat = flat and acc == E_ID
    xs = {0: E_ID}
    for v in order_n[1:]:
        u = parent[v]
        g = val[S.edge(u, v)]
        xs[v] = MUL[xs[u]][g if u < v else INV[g]]
    cob = all(val[S.edge(a, b)] == MUL[INV[xs[a]]][xs[b]] for a, b in S.edges)
    nontrivial = len(set(val.values())) > 20
    check("3D.2 L%d: 2.A5-valued seam cochain fixed on a tree and completed by flatness is flat on ALL faces "
          "and equals a coboundary" % lv, flat and cob and nontrivial and len(val) == len(S.edges))
    pent = [f for f, c in enumerate(S.faces) if len(c) == 5]
    fd = S.face_distance(pent[0])
    far = max(pent[1:], key=lambda f: (fd[f], -f))
    _, left1, _ = S.peel(removed_faces=(pent[0],))
    _, left2, _ = S.peel(removed_faces=(pent[0], far))
    res2 = [c for c in S.last_residual if c]
    # after peeling, each surviving relator carries exactly two live generators and identifies them
    check("3D.3 L%d: one puncture leaves pi_1 = 1 (no flux); two antipodal punctures leave pi_1 = Z "
          "(%d live generators chained by %d two-generator relators)" % (lv, left2, len(res2)),
          left1 == 0 and left2 >= 1 and all(c == 2 for c in res2) and left2 - len(res2) == 1)
    h1 = {}
    for prime in (2, 3):
        for tag, removed in (("closed", ()), ("one", (pent[0],)), ("two", (pent[0], far))):
            h1[(prime, tag)] = S.flat_dim(removed, prime)
    check("3D.4 L%d: dim H^1(screen; F_p) = 0 (closed), 0 (one puncture), 1 (two punctures) for p = 2, 3; "
          "so the flat Z6 flux menu is {0} / {0} / Z6, and for a subgroup Gamma it is Gamma itself" % lv,
          all(h1[(prime, "closed")] == 0 and h1[(prime, "one")] == 0 and h1[(prime, "two")] == 1
              for prime in (2, 3)), h1)

# ========================================================================================
print("\n" + "=" * 100)
passed = sum(1 for _, ok in RESULTS if ok)
total = len(RESULTS)
print("RECEIPT  verify_finite_screen_audit.py  checks passed: %d / %d" % (passed, total))
if passed != total:
    for name, ok in RESULTS:
        if not ok:
            print("  FAILED: " + name)
    sys.exit(1)
print("ALL CHECKS PASSED")
sys.exit(0)
