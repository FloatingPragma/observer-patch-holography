"""An exploratory comparison that borrows no direction calibration from other guides."""

from collections import Counter, defaultdict
from itertools import product
from . import fit
from .fit import Band
from ...unison_tally.meters import require


def observations(rows):
    by_contact = defaultdict(list)
    for row in rows:
        if len(row["path"]) != 2:
            continue
        (i, _), (j, _) = row["path"]
        cell = fit.cell(*row["bends"])
        if j < i:
            i, j = j, i
            cell = cell[::-1]
        eps = row["eps"]
        allowed = [1 - 2 * (Band(*t) + Band(-eps, eps)) for t in row["tap"]]
        by_contact[i, j].append((cell, allowed))
    return by_contact


def square(a):
    s = a * a
    return Band(max(0, s.l), s.h)


def check(pairs):
    # Keeping the union matters when a different power assignment is
    # possible on each visit. Reversing the path transposes D.
    free = {k: [fit.UNIT] for k in fit.CELLS}
    for k, w in pairs:
        free[k] = fit.common(free[k], w)
        require(free[k], "inconsistent axes at a single guide")
    a = fit.common(free["00"], [-x for x in free["11"]])
    b = fit.common(free["01"], free["10"])
    reflection = any((square(x) + square(y)).admits(1) for x, y in product(a, b))

    # Bound det D even if no axis is assumed to reverse. Orthogonal
    # projection bounds each row and column norm by one. Use the
    # observed opposite entries to limit the missing ones.
    bound = {}
    for k in fit.CELLS:
        i, j = map(int, k)
        complements = (f"{1-i}{j}", f"{i}{1-j}")
        radius = min(
            (1 - square(x)).root().h for x in (fit.hull(free[c]) for c in complements)
        )
        bound[k] = fit.hull(fit.common(free[k], [Band(-radius, radius)]))
    x, y, z, t = [bound[k] for k in fit.CELLS]
    return reflection, x * t - y * z


def separately(events, prior=False):
    points = [p for p in events if p["prior"] or not prior]
    counts = Counter()
    examples = []
    for (i, j), pairs in observations(points).items():
        counts["contacts"] += 1
        if len(pairs) < 2:
            continue
        counts["repeat"] += 1
        reflection, det = check(pairs)
        counts["allows" if reflection else "excludes"] += 1
        if det.h < 0:
            counts["obtuse"] += 1
        if det.l > -1:
            counts["excludes_by_det"] += 1
        examples.append(
            dict(homes=[i, j], visits=len(pairs), det=det.values(), allowed=reflection)
        )
    return counts, examples
