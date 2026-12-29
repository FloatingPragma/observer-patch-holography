"""Recover held detector readings from totals. No preparation or ticket enters."""

from functools import cache
from itertools import combinations
from math import log, sqrt

from . import menu
from .exact import Q

AXES = menu.AXES
N = 1280
EPS = sqrt(log(36 / 0.05) / (2 * N))
GRAM = tuple(tuple(menu.dot(p, q) for q in AXES) for p in AXES)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def number(x):
    return float(x.a) + sqrt(5) * float(x.b)


@cache
def weights(keep):
    """For each requested contrast give the coefficients on these inputs."""
    if len(set(keep)) != len(keep) or not set(keep) <= set(range(6)):
        raise ValueError("Invalid axes")
    if len(keep) == 5:
        return tuple(
            tuple(Q(int(i == j)) if i in keep else GRAM[i][j] for j in keep)
            for i in range(6)
        )
    if len(keep) != 3:
        raise ValueError("Use three or five detector totals")
    # Solve all six systems on this restriction of the native table.
    a = [[GRAM[i][j] for j in keep] + list(GRAM[i]) for i in keep]
    for k in range(3):
        pivot = a[k][k]
        a[k] = [x / pivot for x in a[k]]
        for j in range(3):
            if k != j:
                a[j] = [x - a[j][k] * y for x, y in zip(a[j], a[k], strict=True)]
    return tuple(zip(*(row[3:] for row in a), strict=True))


def joint_weights(rows):
    # Constant terms are separate. Axes 1 and 2 have opposite orientation.
    a = tuple(5 * x / 16 for x in rows[0])
    b = tuple(-5 * x / 16 for x in rows[1])
    return (a, b, tuple(-x - y for x, y in zip(a, b, strict=True)))


def predict(given):
    """Return each estimate with an error multiplier on the frequency radius."""
    keep = tuple(sorted(given))
    rows = weights(keep)
    data = [given[i] for i in keep]

    def estimate(row, offset=0):
        return offset + dot(row, data), 2 * sum(map(abs, row))

    return (
        [estimate(row) for row in rows],
        [
            estimate(w, Q(z) / 16)
            for w, z in zip(joint_weights(rows), (5, 5, 6), strict=True)
        ],
    )


def values(counts):
    if (
        len(counts) != 7
        or [len(c) for c in counts] != [2] * 6 + [3]
        or any(sum(c) != N or min(c) < 0 for c in counts)
    ):
        raise ValueError("Incomplete detector totals")
    return ([Q(a - b) / N for a, b in counts[:6]], [Q(x) / N for x in counts[6]])


def damage_candidates(sharp):
    """Retain every possible bad detector. The other five must fit together."""
    candidates = []
    for j in range(6):
        keep = tuple(k for k in range(6) if k != j)
        ok = True
        for i in keep:
            # Eliminate entry j from rows i and j of (2 I - G).
            row = [2 * int(i == k) - GRAM[i][k] - GRAM[i][j] * GRAM[j][k] for k in keep]
            if abs(number(dot(row, [sharp[k] for k in keep]))) > 2 * EPS * number(
                sum(map(abs, row))
            ):
                ok = False
                break
        if ok:
            candidates.append(j)
    return candidates


def residuals(data, held, size):
    sharp, joint = held
    for keep in combinations(range(6), size):
        a, b = predict({i: data[i] for i in keep})
        for i, (mean, err) in enumerate(a):
            if i not in keep:
                yield "sharp", keep, i, abs(number(mean - sharp[i])), EPS * (
                    2 + number(err)
                )
        for i, (mean, err) in enumerate(b):
            yield "joint", keep, i, abs(number(mean - joint[i])), EPS * (
                1 + number(err)
            )


def comparison(data, held, size):
    out = {}
    records = list(residuals(data, held, size))
    for kind in ("sharp", "joint"):
        trials = [r for r in records if r[0] == kind]
        out[kind] = dict(
            count=len(trials),
            fail=sum(r[3] > r[4] for r in trials),
            max_error=round(max(r[3] for r in trials), 8),
            max_fraction=round(max(r[3] / r[4] for r in trials), 8),
            max_bound=round(max(r[4] for r in trials), 8),
        )
    out["rejected_groups"] = len({r[1] for r in records if r[3] > r[4]})
    return out


def evaluate(totals):
    a, b = map(values, totals)
    return dict(
        correct=[{str(n): comparison(s[0], s, n) for n in (3, 5)} for s in (a, b)],
        changed={str(n): comparison(a[0], b, n) for n in (3, 5)},
        damaged=[damage_candidates([Q(-1)] + s[0][1:]) for s in (a, b)],
        untouched=[damage_candidates(s[0]) for s in (a, b)],
    )
