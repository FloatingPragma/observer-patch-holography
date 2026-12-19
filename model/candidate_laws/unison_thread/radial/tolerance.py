"""Certify the station triples by integer supporting lines, then fit constant delays."""

from fractions import Fraction
import json
import numpy as np

from . import stations, sky

# Launch labels proposed by the Universes team. All times, comparisons
# and certificates below are computed from the two sealed histories.
TRIPLES = {
    "phase": (((21, 34, 228), (20, 27, 35)), ((28, 38, 43), (15, 24, 220))),
    "confirm": (((29, 37, 3841), (16, 31, 4496)), ((25, 42, 4505), (21, 26, 3832))),
}


def certify(y, positions):
    """Match the proposed gap at one triple and bound all other triples."""
    i, j, k = positions
    if not 0 <= i < j < k < len(y):
        raise ValueError("bad candidate")
    n = len(y)
    scale = k - i
    y = np.asarray(y, dtype="i8")
    gap = int(scale * y[j] - (k - j) * y[i] - (j - i) * y[k])
    if gap < 0:
        raise ValueError("not a maximum")
    # At each m seek a line below every point through (m,y_m-gap/scale).
    # Floating point nominates a slope. Only integer cross products certify it.
    if 4 * n * n * int(abs(y).max()) >= 2**62:
        raise ValueError("use larger integers")
    t = np.arange(n, dtype="i8")
    scaled = scale * y
    for m in range(1, n - 1):
        base = scaled[m] - gap
        left = int(np.argmax((base - scaled[:m]) / (m - t[:m])))
        slope = base - scaled[left]
        if np.any((scaled - base) * (m - left) < slope * (t - m)):
            raise ValueError("unsupported gap")
    return Fraction(gap, scale)


def collinear(data, rays, tolerance):
    """F_k is future arrival at reference k, P_k the inverse of F_(1-k)."""
    if any(b <= 0 for _, b in rays):
        raise ValueError("noncausal fit")
    worst = Fraction(0)
    for k, (a, b) in enumerate(rays):
        other, rate = rays[1 - k]
        for i, (p, f) in enumerate(data[:, k, :]):
            F = a + b * i
            P = (i - other) / rate
            if F <= P:
                raise ValueError("ordering of stations")
            if i == 0 or p < 0 or f >= len(data):
                continue
            p, f = int(p), int(f)
            worst = max(worst, p - P, P - p - 1, f - 1 - F, F - f)
    if worst > tolerance:
        raise ValueError("violates radar bins")
    return worst


def verify(panel):
    data = stations.read(panel)
    table = []
    lags = [[], []]
    need = Fraction(0)
    for column, home in enumerate((0, 1279)):
        events = data[:, column, :]
        times = np.flatnonzero(
            (np.arange(len(events)) > 0)
            & (events[:, 0] >= 0)
            & (events[:, 1] < len(data))
        )
        if not np.all(np.diff(times) == 1):
            raise ValueError("interrupted band")
        p, f = events[times].T
        lags[column].append(f - times)
        lags[1 - column].append(times - p)
        for sign, values in enumerate((-p, f)):
            trip = TRIPLES[panel][column][sign]
            gap = certify(values, [int(i - times[0]) for i in trip])
            width = (gap - 1) / 2
            need = max(width, need)
            table.append(
                dict(
                    reference=home,
                    quantity="f" if sign else "-p",
                    witness=[[t, *events[t].tolist()] for t in trip],
                    gap=str(gap),
                    extra=str(width),
                )
            )
    intervals = []
    for chunks in lags:
        delta = np.concatenate(chunks)
        lo, hi = int(delta.min()), int(delta.max())
        midpoint = Fraction(lo + hi - 1, 2)
        intervals.append(dict(minimum=lo, maximum=hi, direct=str(midpoint)))
    feasible = max(Fraction(b["maximum"] - b["minimum"] - 1, 2) for b in intervals)
    if feasible < need or sum(Fraction(x["direct"]) for x in intervals) <= 0:
        raise ArithmeticError("empty or inconsistent fit")
    rays = [(Fraction(row["direct"]), Fraction(1)) for row in intervals]
    if collinear(data, rays, feasible) != feasible:
        raise ValueError("loose stationary fit")
    if panel == "phase":
        rays[1] = (Fraction(1601, 205), Fraction(207, 205))
    upper = collinear(data, rays, feasible)
    if upper < need:
        raise ValueError("inconsistent lower bound")
    return dict(
        checks=table,
        lower=str(need),
        static=intervals,
        static_upper=str(feasible),
        rays=[[str(a), str(b)] for a, b in rays],
        upper=str(upper),
        gap=str(upper - need),
    )


if __name__ == "__main__":
    print(json.dumps({tag: verify(tag) for tag in sky.KEYS}, indent=1, allow_nan=False))
