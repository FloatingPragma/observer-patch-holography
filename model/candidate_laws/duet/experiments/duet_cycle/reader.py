"""Clock, work and curvature from anonymous counts. All intervals are simultaneous."""

from math import asin, cos, log, pi, sqrt
from scipy.stats import beta

from .run import ANGLES, SHOTS, STOPS

TAIL = 0.01 / (2 * (216 + 16))
SMALL, LARGE = (2 * (1 - cos(t)) / 3 for t in ANGLES[1:])
TOTAL = SHOTS * len(ANGLES) * len(STOPS)


def limits(k, n):
    if not 0 <= k <= n or n < 1:
        raise ValueError("Invalid count")
    return (
        0.0 if k == 0 else float(beta.ppf(TAIL, k, n - k + 1)),
        1.0 if k == n else float(beta.isf(TAIL, k + 1, n - k)),
    )


def invert(hits):
    branches = [(0.0, pi / 2)]
    for n, k in zip(STOPS, hits, strict=True):
        a, b = (asin(sqrt(p)) for p in limits(k, SHOTS))
        keep = []
        for left, right in branches:
            for j in range(int(left * n / pi), int(right * n / pi) + 1):
                for lo, hi in ((a, b), (pi - b, pi - a)):
                    x, y = max(left, (j * pi + lo) / n), min(right, (j * pi + hi) / n)
                    if x <= y:
                        if keep and x <= keep[-1][1]:
                            keep[-1] = keep[-1][0], max(y, keep[-1][1])
                        else:
                            keep.append((x, y))
        if not keep:
            raise ValueError("Incompatible beats")
        branches = keep
    return branches


def estimate(before, after, hits):
    # Take outer bounds across all surviving branches, including any gaps.
    p, q = limits(before, TOTAL), limits(after, TOTAL)
    branches = [invert(row) for row in hits]
    zero, near, far = [(row[0][0], row[-1][1]) for row in branches]
    if min(p + q) <= 0:
        raise ValueError("Clock may be stopped")
    work = log(p[0] / q[1]), log(p[1] / q[0])
    rest = zero[0] / p[1], zero[1] / p[0]
    h = (
        (cos(near[1]) - cos(far[0])) / (LARGE - SMALL),
        (cos(near[0]) - cos(far[1])) / (LARGE - SMALL),
    )
    a = max(0.0, cos(near[1]) + SMALL * h[0]), min(1.0, cos(near[0]) + SMALL * h[1])
    if a[0] > a[1] or h[0] <= 0:
        raise ValueError("No resolved positive crossing scale")
    inertia = p[0] * sqrt(1 - a[1] ** 2) / h[1], p[1] * sqrt(1 - a[0] ** 2) / h[0]
    scale = (
        (far[0] ** 2 - zero[1] ** 2) / (2 * LARGE),
        (far[1] ** 2 - zero[0] ** 2) / (2 * LARGE),
    )
    return dict(
        p=p,
        q=q,
        branches=branches,
        work=work,
        rest=rest,
        inertia=inertia,
        h=h,
        scale=scale,
    )


if __name__ == "__main__":
    from .records import read

    digest, records = read()
    print(digest)
    for i, (anon, paid, waits) in enumerate(records):
        r = estimate(*anon)
        print(i, paid, waits, [len(row) for row in r["branches"]])
        for key in ("work", "rest", "inertia", "h", "scale", "p"):
            print(key, *(round(v, 7) for v in r[key]))
