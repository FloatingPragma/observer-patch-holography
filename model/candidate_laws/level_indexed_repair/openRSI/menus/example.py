"""Exact PC-091397 21-setting construction. Python 3.10+, standard library."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product


@dataclass(frozen=True)
class Q:
    """a + b sqrt(2)."""

    a: F = F(0)
    b: F = F(0)

    def __add__(self, other):
        other = coerce(other)
        return Q(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        other = coerce(other)
        return Q(
            self.a * other.a + 2 * self.b * other.b,
            self.a * other.b + self.b * other.a,
        )

    __rmul__ = __mul__

    def nonnegative(self):
        if self.a >= 0:
            return self.b >= 0 or self.a**2 >= 2 * self.b**2
        return self.b >= 0 and 2 * self.b**2 >= self.a**2


def coerce(a):
    return a if isinstance(a, Q) else Q(F(a))


ZERO = Q()
ONE = Q(F(1))
C = Q(b=F(1, 2))
HALF = F(1, 2)


def string_matrix(word):
    local = dict(
        I=((1, 0), (0, 1)), Z=((1, 0), (0, -1)), X=((0, 1), (1, 0)), J=((0, -1), (1, 0))
    )
    result = [[1]]
    for char in word:
        result = [
            [a * b for a in row for b in line] for row in result for line in local[char]
        ]
    return result


def menus(side):
    menu = {i: [] for i in range(3)}
    tests = list(combinations(range(3), 2)) * 3
    for i, pair in enumerate(tests, start=3):
        menu[i] = list(pair)
        for u in pair:
            menu[u].append(i)
    arrows = [(j + side) % 9 for j in range(9)]
    for i, j in enumerate(arrows, start=12):
        menu[i] = [0, j + 12]
        menu[0].append(i)
    menu[0].append(0)
    return menu


MENU = [menus(s) for s in range(2)]
PARTNER = {0: 3, 1: 5, 2: 4, 3: 0, 5: 1, 4: 2}
N = len(MENU[0])


def check_graph():
    graph = defaultdict(set)
    for side, menu in enumerate(MENU):
        for u, answers in menu.items():
            assert len(set(answers)) == len(answers) >= 2
            for v in answers:
                if u in MENU[1 - side][v]:
                    graph[side, u].add((1 - side, v))
            if u in PARTNER:
                assert PARTNER[u] in answers and PARTNER[PARTNER[u]] == u
            if u >= 12:
                assert graph[side, u] == {(1 - side, 0)}
    reached = {(0, 0)}
    for _ in range(2 * N):
        reached |= set().union(*(graph[v] for v in reached))
    assert len(reached) == 2 * N
    for i, j in combinations(range(3), 2):
        for menu in MENU:
            assert sum(pair == [i, j] for pair in menu.values()) >= 3


def unroll(word):
    return tuple(coerce(t) for row in string_matrix(word) for t in row)


IDENTITY = unroll("II")
A, B, D = map(unroll, ("XI", "ZX", "ZZ"))
J = unroll("IX")


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(t, a):
    return tuple(t * x for x in a)


def transpose(a):
    return tuple(a[j * 4 + i] for i, j in product(range(4), repeat=2))


@cache
def mul(a, b):
    return tuple(
        sum((a[4 * i + k] * b[4 * k + j] for k in range(4)), ZERO)
        for i, j in product(range(4), repeat=2)
    )


@cache
def tr(a):
    return sum(a[::5], ZERO) * F(1, 4)


def check_projector(a):
    assert a == transpose(a) and mul(a, a) == a


def label(side, u):
    if u == 0:
        return A
    if u == 1 or (side == 0 and u >= 12):
        return scale(-1, A)
    return B if u == 2 else (A if side == 0 else D)


def send(side, u):
    if side == 0:
        return J
    return D if u < 3 else IDENTITY


def process():
    for a in (A, B, D, J, IDENTITY):
        assert transpose(a) == a and mul(a, a) == IDENTITY
    for a in (A, B, D):
        assert tr(a) == ZERO
    for x, y in product(range(N), repeat=2):
        j, k = send(0, x), send(1, y)
        b, a = label(0, x), label(1, y)
        # Exactly one anticommutation makes the tensor terms anticommute.
        for f, g, sign in ((j, a, 1 if y < 3 else -1), (k, b, -1 if y < 3 else 1)):
            assert mul(f, g) == scale(sign, mul(g, f))


def instrument(side, u):
    g = send(side, u)
    if u in PARTNER:
        replies = [(PARTNER[u], IDENTITY)]
    else:
        a, b = MENU[side][u]
        target = label(1 - side, a)
        other = label(1 - side, b)
        if side == 0 and u >= 12:
            q = target
            assert tr(mul(q, other)) == ZERO
        else:
            norm = HALF if target == scale(-1, other) else C
            q = scale(norm, add(target, scale(-1, other)))
        assert mul(q, q) == IDENTITY
        replies = [
            (a, scale(HALF, add(IDENTITY, scale(-1, q)))),
            (b, scale(HALF, add(IDENTITY, q))),
        ]
    result = []
    total = scale(0, IDENTITY)
    for answer, e in replies:
        assert answer in MENU[side][u]
        for z in (-1, 1):
            f = mul(e, scale(HALF, add(IDENTITY, scale(z, g))))
            check_projector(f)
            total = add(total, f)
            result.append((answer, z, f))
    assert total == IDENTITY
    return result


@cache
def coefficients(e, f, j, k, b, a):
    return (tr(e) * tr(f), tr(mul(e, j)) * tr(mul(f, b)), tr(mul(e, a)) * tr(mul(f, k)))


def score(cards, forward, backward):
    assert (ONE - forward * forward - backward * backward).nonnegative()
    loss = ZERO
    for x, y in product(range(N), repeat=2):
        total = ZERO
        for (r, z, e), (s, t, f) in product(cards[0][x], cards[1][y]):
            h, u, v = coefficients(
                e, f, send(0, x), send(1, y), label(0, x), label(1, y)
            )
            p = h + z * forward * u + t * backward * v
            assert p.nonnegative()
            total += p
            if r == y or s == x:
                loss += p
        assert total == ONE
    return loss


def check():
    check_graph()
    process()
    cards = [[instrument(i, u) for u in range(N)] for i in range(2)]
    for a, b in [(C, C), (C, ZERO), (ZERO, C), (ZERO, ZERO)]:
        value = score(cards, a, b)
        print("Directions", int(a != ZERO), int(b != ZERO), "score", value)
        if a == b == C:
            assert value == Q(F(32), -F(35, 4))
            assert not (value + F(N * N, 400) - N).nonnegative()
        else:
            assert (value - N).nonnegative()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
