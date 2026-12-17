"""Predict the loop from signed charges and fields. Unresolved colours enter by swap parity."""

from collections import defaultdict
from functools import lru_cache
from itertools import product

from flint import acb, arb, ctx

MODELS = ("ordinary", "twisted", "graded")
LATER = (7, 11, 17, 31)


def offset(q):
    if len(q) != 4 or q.count(-3) != 2 or not set(q) <= {-3, 0, 1}:
        raise ValueError("Four stations and two negative singles required")
    return next(i for i in range(3) if (q[0] < 0) == (q[1 + (i + 1) % 3] < 0))


def coefficient(links, moved):
    """The diagonal and transmitted entries in the distinct-charge two-state block."""
    a, b = [arb(sum(e * e for e in f)) / 108 for f in (links, moved)]
    g = arb.pi() / 4
    d = (a - b) / 2
    r = (g * g + d * d).sqrt()
    phase = acb(0, -g - (a + b) / 2).exp()
    return phase * acb(r.cos(), -d * r.sin() / r), phase * acb(0, g * r.sin() / r)


def visit(q, fields, k, odd, law):
    """Use increasing station index to order the two colours or the two negatives."""
    i = k + 1
    if q[0] == q[i]:
        factor = acb(0, -arb(sum(e * e for e in fields)) / 108).exp()
        if (q[0] == 1 and odd) or (q[0] < 0 and law == "graded"):
            factor *= acb(0, -1)
        return [(q, fields, factor)]

    next_q, moved = list(q), list(fields)
    next_q[0], next_q[i] = q[i], q[0]
    moved[k] += q[i] - q[0]
    stay, hop = coefficient(fields, moved)
    if -3 in (q[0], q[i]) and law != "ordinary" and -3 in q[1:i]:
        hop = -hop
    if odd and 1 in (q[0], q[i]) and 1 in q[1:i]:
        hop = -hop
    return [(q, fields, stay), (tuple(next_q), tuple(moved), hop)]


def witness(p):
    """Halfway marks are indexed by bits 1, 2 and 4 for the ordered three leaves."""
    return p[0] - p[2] - 2 * (p[1] - p[3] + p[4] - p[6])


def continuations(q, fields, odd, law, late):
    """Separate the four returning negative histories before summing over terminal records."""
    skip = offset(q)
    if law not in MODELS or (odd and q.count(1) != 2):
        raise ValueError("Check sign control and spectator sector")

    @lru_cache(maxsize=None)
    def gate(word, flux, k):
        return visit(word, flux, k, odd, law)

    success = arb(1)
    for k in range(skip):
        success *= abs(gate(q, fields, k)[0][2]) ** 2

    def advance(table, j, track):
        k = (skip + j) % 3
        out = defaultdict(acb)
        for (word, flux, history), z in table.items():
            for new, result, factor in gate(word, flux, k):
                changed = (word[0] < 0) != (new[0] < 0)
                path = (history << 1) + int(changed) if track else 0
                out[new, result, path] += z * factor
        return out

    start = {(q, fields, 0): acb(1)}
    states = start
    for j in range(6):
        states = advance(states, j, True)
    paths = {0b000000: 0, 0b100100: 1, 0b001001: 4, 0b111111: 7}
    terminal = {p: {} for p in paths.values()}
    for (word, flux, history), z in states.items():
        if all((a < 0) == (b < 0) for a, b in zip(q, word, strict=True)):
            terminal[paths[history]][word, flux] = z

    def returning(mask):
        # A first-list leaf flips precisely when that leaf's negative bit changes.
        summed = defaultdict(acb)
        for history, alternatives in terminal.items():
            for key, z in alternatives.items():
                summed[key, history & mask] += z
        return success * sum(abs(z) ** 2 for z in summed.values())

    returns = [returning(mask) for mask in range(8)]
    rates = []
    if late:
        states = start
        for j in range(max(LATER)):
            states = advance(states, j, False)
            if j + 1 in LATER:
                rates.append([success * sum(abs(z) ** 2 for (w, _, _), z in states.items() if w[i] < 0)
                              for i in range(4)])
    return dict(prefix=skip, passed=success, returns=returns, later=rates)


@lru_cache(maxsize=None)
def predictions(charges, fields, odd=False, law="ordinary"):
    """Read the three aligned fields and four initial charges. No launch or spectator tags."""
    with ctx.workprec(144):
        result = continuations(charges, fields, odd, law, True)
        values = [result["passed"], *result["returns"], *sum(result["later"], [])]
        if any(not x.rad() < arb("1e-14") for x in values):
            raise ArithmeticError("Unresolved interval")
        return tuple(float(x) for x in values)


def sectors():
    """All compatible terminal charge patterns, even and odd spectator colour sectors."""
    for q in product((-3, 0, 1), repeat=4):
        if q.count(-3) == 2:
            yield q, (q[0] + 3, 0, 0), False
            if q.count(1) == 2:
                yield q, (q[0] + 3, 0, 0), True
