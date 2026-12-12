"""A free material booking on the homogeneous honeycomb, with sharp electric strings.

A basis label consists of the weak lower site, three sorted colour sites and
oriented electric increments on all links with nonzero increments. The colours
are in the antisymmetric line. Every transition weight is 18 times its action.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import sqrt

from .....electric import swap_term

A = (0, 0, 0)
B = (1, 0, 0)
MODES = ((0, 0, 1, 1), (0, -2, -1, 1))


def require(test, note):
    if not test:
        raise ValueError(note)


@cache
def around(v):
    s, i, j = v
    d = 2 * s - 1
    return ((1 - s, i, j), (1 - s, i + d, j), (1 - s, i, j + d))


def star(c):
    return (c, *around(c))


def sites10(c=A):
    return (*star(c), *(b for a in around(c) for b in around(a) if b != c))


def bfs(c, r):
    depths = {c: 0}
    for i in range(r):
        for q in [t for t in depths if depths[t] == i]:
            for v in around(q):
                depths.setdefault(v, i + 1)
    return depths


def current(record, x, y, value):
    if y < x:
        x, y, value = y, x, -value
    record[x, y] += value
    if record[x, y] == 0:
        del record[x, y]


def parity(labels):
    return (-1) ** sum(b < a for a, b in combinations(labels, 2))


def canonical(c, i):
    st = star(c)
    weak = st[i]
    others = [a for a in st if a != weak]
    links = Counter()
    for leaf in st[1:]:
        current(links, c, leaf, 3 if leaf == weak else -1)
    return ((weak, *sorted(others)), tuple(sorted(links.items()))), parity(others)


def launch(c, col):
    return {
        state: v * sign
        for j, v in enumerate(col)
        for state, sign in [canonical(c, j)]
        if v
    }


def connected(st):
    found = {next(iter(st))}
    for _ in range(3):
        found |= {v for a in found for v in around(a) if v in st}
    return found == set(st)


def animals(c):
    bank = {frozenset([c])}
    for _ in range(3):
        bank = {st | {v} for st in bank for a in st for v in around(a) if v not in st}
    return bank


@cache
def moves(st):
    return tuple((a, b) for a in sorted(st) for b in around(a) if b not in st)


def supports(st):
    for a, b in moves(st):
        yield (st - {a}) | {b}


def check_geometry():
    # Translation puts one occupied owner at A or B. Grow every connected animal.
    rows = Counter()
    for c in (A, B):
        shapes = animals(c)
        require(len(shapes) == 28, "Missing four-site animal")
        for st in shapes:
            require(connected(st) and len(moves(st)) == 6, "Wrong connected boundary")
            for t in supports(st):
                parents = [p for p in supports(t) if connected(p)]
                require(
                    not connected(t) and len(moves(t)) >= 8, "Connected one-hop image"
                )
                require(1 <= len(parents) <= 2, "Re-entry count")
                if st == frozenset(star(c)):
                    require(parents == [st], "Ambiguous star parent")
                rows[len(parents)] += 1
    return dict(rows)


def gauss(state):
    (weak, *colors), field = state
    balance = Counter()
    for (a, b), e in field:
        if b not in around(a):
            return False
        balance[a] += e
        balance[b] -= e
    return balance == Counter({weak: -3, **{v: 1 for v in colors}})


@cache
def shift(left, right, f):
    term = swap_term(left, right, f)
    require((term.left, term.right) == (right, left), "Material swap differs")
    return term.flux - f


@cache
def transitions(sites, field, medium):
    """Sum all active edges of 18 H. Identical spectator edges contribute zero."""
    require(medium in (0, 4), "Wrong background")
    weak, *colors = sites
    st = frozenset(sites)
    f = Counter(dict(field))
    # Every colour-colour transposition has eigenvalue -1 in the singlet.
    diag = sum(v * v for v in f.values())
    diag += 18 * sum(v in colors for a in colors for v in around(a) if v > a)
    diag += (9 + 144 * (medium == 0)) * len(moves(st))
    diag += 9 * sum(v in colors for v in around(weak))
    out = [(sites, field, diag)]
    for a, b in (*moves(st), *((weak, v) for v in around(weak) if v in colors)):
        ff = f.copy()
        left = 5 if a == weak else 1
        right = 1 if b in colors else medium
        old = f[a, b] - f[b, a]
        current(ff, a, b, shift(left, right, old))
        nxt = tuple(b if s == a else a if s == b else s for s in sites)
        ordered = (nxt[0], *sorted(nxt[1:]))
        out.append((ordered, tuple(sorted(ff.items())), -9 * parity(nxt[1:])))
    return tuple(out)


def action(bank, medium, admit=None):
    out = Counter()
    for (sites, f), v in bank.items():
        for a, b, t in transitions(sites, f, medium):
            if admit is None or admit(a):
                out[a, b] += t * v
    return {k: v for k, v in out.items() if v}


def dot(u, v):
    return sum(x * v.get(s, 0) for s, x in u.items())


def moments(medium, order=11):
    """Full angular block. A displacement lower bound removes unreachable paths."""
    distances = [bfs(x, order + 1) for x in star(B)]

    @cache
    def remaining(st):
        return min(
            sum(d.get(v, order + 1) for v, d in zip(ts, distances, strict=True))
            for ts in permutations(st)
        )

    require(remaining(frozenset(star(A))) == 6, "Wrong translation distance")
    output = {}
    for j, col in enumerate(MODES):
        state = launch(A, col)
        for n in range(order + 1):
            for i, final in enumerate(MODES):
                value = dot(launch(B, final), state)
                if i != j:
                    require(value == 0, "Cross-orientation transition")
                else:
                    output[j, n] = Q(value, sum(v * v for v in col) * 18**n)
            if n < order:
                state = action(
                    state,
                    medium,
                    lambda sites: remaining(frozenset(sites)) <= order - n - 1,
                )
                require(all(gauss(s) for s in state), "Electric string lost")
    return [[output[j, n] for n in range(order + 1)] for j in range(2)]


def ritz_data(col):
    """Measure both material moments and the residual of the one-hop trial."""
    seed = launch(A, col)
    h = action(seed, 0)
    tail = {s: v for s, v in h.items() if s not in seed}
    htail = action(tail, 0)
    E = Q(dot(seed, h), 18 * dot(seed, seed))
    coupling = Q(dot(tail, tail), 18**2 * dot(seed, seed))
    excess = Q(dot(tail, htail), 18 * dot(tail, tail)) - E
    variance = (
        Q(dot(htail, htail), 18**2 * dot(tail, tail)) - (E + excess) ** 2 - coupling
    )
    require(all(h[s] == 18 * E * v for s, v in seed.items()), "Isolated line differs")
    require(all(gauss(s) for s in htail), "Inconsistent Ritz sector")
    require(
        E == Q(487, 9) and coupling == Q(3, 2) and excess == Q(442, 27),
        "Changed coupling",
    )
    lam = 2 / (float(excess) + sqrt(excess**2 + 4 * coupling))
    norm = 1 + coupling * lam**2
    # Exact rational enclosures used by the all-time bound.
    bound = Q(61, 1000)
    require(coupling * bound**2 + excess * bound > 1 and variance >= 0, "Ritz bound")
    require(variance * coupling * bound**2 < Q(14, 100) ** 2, "Residual too large")
    return dict(
        E=E,
        coupling_sq=coupling,
        excess=excess,
        variance_factor=variance,
        lam=lam,
        normalization_sq=norm,
        ritz_energy=float(E) - coupling * lam,
        residual=sqrt(variance * coupling * lam**2 / norm),
    )


def geometry():
    rows = check_geometry()
    # The mixed vector fixes the off-diagonal norm of the two real residuals.
    mixed = tuple(x + y for x, y in zip(*MODES, strict=True))
    lines = [ritz_data(v) for v in (*MODES, mixed)]
    require(lines[0] == lines[1] == lines[2], "Ritz direction dependence")
    return dict(
        reentry=rows,
        ritz=lines[0],
        angular_moments={str(m): moments(m) for m in (0, 4)},
    )
