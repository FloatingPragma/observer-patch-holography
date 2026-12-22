"""Sharp affine clock bounds from two non-adjacent endpoints' active reports."""

from fractions import Fraction as Q
import json

from . import read, guard


def narrow(lines):
    """For each slope keep the largest intercept and one pair of witnesses."""
    best = {}
    for m, b, i, j in lines:
        if m not in best or b > best[m][0]:
            best[m] = (b, i, j)
    return [(m, *best[m]) for m in sorted(best)]


def minimum(lines, left, right):
    """Lowest point on the upper envelope of affine lines over a closed interval."""
    hull = []
    for m, b, i, j in narrow(lines):
        while hull:
            last, lm, lb, _, _ = hull[-1]
            start = Q(lb - b, m - lm)
            if last is None or start > last:
                break
            hull.pop()
        hull.append((start if hull else None, m, b, i, j))
    choices = [left, right] + [x for x, *_ in hull[1:] if left <= x <= right]
    value, rate = min((max(m * x + b for _, m, b, _, _ in hull), x) for x in choices)
    active = [[m, b, i, j] for _, m, b, i, j in hull if m * rate + b == value]
    return rate, value, active


def comparison(cycles):
    events = [
        (o["start"], o["reply"]["receive"], o["reply"]["send"], o["stop"])
        for o in cycles
    ]
    # h+p r_i >= a_i-1+L, h+p(s_j-1) <= u_j-L.
    # Twice a common one-way minimum must therefore be at most
    # u_j-a_i+1+p(r_i-s_j+1), for every pair including i=j.
    order = narrow(
        (s - r - 1, a - u - 1, i, j)
        for i, (a, r, _, _) in enumerate(events)
        for j, (_, _, s, u) in enumerate(events)
    )
    lo, hi = Q(0), None
    for m, b, i, j in order:
        if m < 0:
            lo = max(lo, Q(-b, m))
        if m > 0:
            hi = Q(-b, m) if hi is None else min(hi, Q(-b, m))
        if not m and b > 0:
            raise ValueError("order inconsistent")
    if not (0 < lo <= 1 <= hi):
        raise ValueError("clock bracketing")
    p, cost, support = minimum(order, lo, hi)
    # At each p a single duration +/- e must intersect the time
    # intervals for all outward and all returning signals. Compare
    # the largest lower and smallest upper end in each direction.
    lines = [(0, 0, -1, -1)]
    for i, (a, r, s, u) in enumerate(events):
        for j, (v, w, x, y) in enumerate(events):
            lines.extend(((r - 1 - w, v - a - 1, i, j), (x - 1 - s, u - y - 1, i, j)))
    rate, spread, active = minimum(lines, lo, hi)

    def at(z):
        f = min(z * r - a + 1 for a, r, _, _ in events)
        g = min(u - z * (s - 1) for _, _, s, u in events)
        offset = (g - f) / 2
        length = (g + f) / 2
        width = max(
            [Q(0)]
            + [offset + z * (r - 1) - a - length for a, r, _, _ in events]
            + [u - 1 - offset - z * s - length for _, _, s, u in events]
        )
        return dict(
            rate=str(z),
            offset=str(offset),
            max_lower_bound=str(length),
            distance_for_best_fit=str(length + width / 2),
            smallest_error=str(width / 2),
        )

    if (
        Q(at(p)["max_lower_bound"]) != -cost / 2
        or Q(at(rate)["smallest_error"]) != spread / 2
    ):
        raise ArithmeticError("inconsistent bounds")
    return dict(
        n=len(events),
        p_min=str(lo),
        p_max=str(hi),
        feasible={str(test): lo <= test <= hi for test in (Q(170, 171), Q(172, 171))},
        endpoints=[[m, b, i, j] for m, b, i, j in order if m and Q(-b, m) in (lo, hi)],
        unit=at(Q(1)),
        largest_common_floor=at(p),
        floor_witness=support,
        best_fit=at(rate),
        fit_witness=active,
    )


def report():
    return {
        k: comparison(v["cycles"])
        for panel in (read.report(), guard.report())
        for k, v in panel.items()
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
