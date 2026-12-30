"""Audit the extent of the signed record across the two arms, modulo three."""

from collections import Counter
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
joint = run_path(str(HERE / "joint.py"))
profile = HERE.parents[1] / "particle_identification/families/face_returns/bounded_charge"


def restrictions(forms, order):
    """Image of all grounded ternary meters on these six stations."""
    generators = set().union(*(forms[h] for h in order))
    span = {(0,) * len(order)}
    for g in generators:
        column = tuple(forms[h].get(g, 0) for h in order)
        if column not in span:
            span = {tuple((b + a * c) % 3 for b, c in zip(v, column))
                    for a in range(3) for v in span}
    return span


def extent(values):
    x, a, b, d, e, y = values
    if not x:
        return "zero"
    if (a + b - 2*x) % 3:
        return "trail"
    if d != a or e != b:
        return "two"
    if d == e == y:
        return "point"
    return "one"


def audit():
    _, near, q, forms = run_path(str(profile / "profile.py"))["study"]()
    counts = Counter()
    seen = set()
    for level, seed, books in joint["reader"]["openings"](fresh=True):
        if level == 202:
            for x, _, arms, witness, event in joint["score"](books, Counter()):
                left, right = arms
                order = (x, left.first, right.first, left.second, right.second, left.target)
                assert all(books[h].near == tuple(near[h]) for h in order)
                assert len(set(order)) == 6 and order[-1] not in near[x]
                orbit = restrictions(forms, order)
                fixed = tuple(q[h] % 3 for h in order)
                assert fixed in orbit
                assert not any(extent(z) == "point" for z in orbit)
                counts["fixed", extent(fixed)] += 1
                counts["possible"] += any(extent(z) == "one" for z in orbit)
                counts["larger"] += any(extent(z) == "two" for z in orbit)
                if witness:
                    counts["confirmed", extent(fixed)] += 1
                    counts["larger_confirmed"] += any(extent(z) == "two" for z in orbit)
                    counts["same_centre"] += any(
                        extent(z) == "two" and z[0] == z[-1] for z in orbit
                    )
                    if extent(fixed) == "two":
                        assert (seed, order, fixed) == (
                            83301, (2383, 2536, 2230, 2379, 2083, 2226), (2, 1, 0, 0, 1, 0)
                        )
                counts["available"] += any(z[0] for z in orbit)
                counts["earlier"] += bool(witness)
                seen.add(tuple(sorted(order)))
        del books
    counts["circuits"] = len(seen)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(audit())
