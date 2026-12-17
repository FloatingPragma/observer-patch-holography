"""Inference from terminal frequencies, supplied units and public contact order only."""

from collections import deque
from fractions import Fraction
from math import sqrt

from flint import arb, ctx

T = 26
GUARD = 1e-11


def window(n, N):
    """Two-sided Bernstein interval centered at the empirical proportion."""
    if not 0 <= n <= N:
        raise ValueError("invalid terminal count")
    a = n / N
    err = sqrt(2 * T * a / N) + 8 * T / (3 * N) + GUARD
    return max(0.0, a - err), min(1.0, a + err)


def calendar(reg, index):
    slots = {}
    last = {x: 0 for x in reg["sites"]}
    for k in reg["trees"][index]:
        _, x, y = reg["order"][k]
        slots[k] = last[x] = last[y] = 1 + max(last[x], last[y])
    return slots, max(slots.values())


def paths(reg, index, sender):
    """Root the registered tree. Use contact order within each parent's own cycle."""
    slots, period = calendar(reg, index)
    nodes = {x: [] for x in reg["sites"]}
    for k in reg["trees"][index]:
        _, a, b = reg["order"][k]
        nodes[a].append((k, b, 1))
        nodes[b].append((k, a, -1))
    assert len(nodes[sender]) == 1
    children = {}
    timed = {sender: 0}
    depth = {sender: 0}
    incoming = {}
    q = deque([sender])
    while q:
        x = q.popleft()
        offers = []
        for k, y, direction in nodes[x]:
            if incoming.get(x) == k:
                continue
            assert y not in timed
            f = timed[x] + 1 + (slots[k] - timed[x] - 1) % period
            timed[y] = f
            depth[y] = depth[x] + 1
            offers.append((f, y, k, direction))
            incoming[y] = k
            q.append(y)
        children[x] = sorted(offers)
    assert len(timed) == len(nodes)
    return children, timed, depth


def probability(j, level):
    """Ball for the off-diagonal probability, independent of the common energy zero."""
    g = arb.pi() / 4
    u = g * g + (arb(j * (2 * level + j)) / 216) ** 2
    assert 0 < u.sqrt() < arb.pi()
    return g * g * u.sqrt().sin() ** 2 / u


def fit_one(reg, index, records, j):
    root = reg["runs"][0][0]
    children, times, _ = paths(reg, index, root)
    shots = reg["shots"]
    observed = {i: window(n, shots) for i, t, n in records if times[i] == t}
    assert len(observed) == 14 and root not in observed
    observed[root] = (1.0, 1.0)
    out = {}
    for x, panel in children.items():
        low, high = observed[x]
        for _, y, k, sign in panel:
            lo, hi = observed[y]
            assert low > hi
            # All inputs have a guard. One extra allowance covers floating subtraction.
            xlo = max(0.0, lo / (high + GUARD) - GUARD)
            xhi = min(1.0, hi / (low - GUARD) + GUARD)
            choices = []
            with ctx.workprec(144):
                for e in range(-4, 5):
                    p = probability(j, e * sign)
                    if not (p < arb(xlo) or p > arb(xhi)):
                        choices.append(e)
            out[k] = {"lower": xlo, "upper": xhi, "levels": choices}
            low, high = low - hi, high - lo
    return out


def solve(reg, training):
    """Fail closed on any inconsistency or remaining ambiguity."""
    banks = []
    result = {}
    for index, panel in enumerate(training):
        singles = [
            fit_one(reg, index, records, j)
            for records, j in zip(panel, (3, 4), strict=True)
        ]
        both = {}
        for k in reg["trees"][index]:
            a, b = singles
            allowed = set(a[k]["levels"]) & set(b[k]["levels"])
            if len(allowed) != 1:
                raise ValueError((index, k, sorted(allowed)))
            [value] = allowed
            if k in result and result[k] != value:
                raise ValueError("incompatible overlapping contact")
            result[k] = both[k] = value
        banks.append({"single_settings": singles, "common": both})
    fields = [result[i] for i in range(len(reg["order"]))]
    return {
        "panels": banks,
        "recovered": fields,
        "electric_change": str(Fraction(sum(x * x for x in fields), 18)),
    }
