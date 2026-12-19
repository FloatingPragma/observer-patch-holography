"""Conditional variation bound from the 397 trip and 394 calibration."""

from fractions import Fraction as F
import json
from math import log, pi, sqrt

from ..ring_scale import bound, pack, read

CHORD = F("0.1365708")
Q_LO, Q_HI = F("0.06147"), F("0.061472")
A, Z = F("1.443"), F("0.03486")
LOG_FLOOR = F("6.71263")
SHIFT = F("98.55")
MARGIN = F("1e-8")


def require(ok, note):
    if not ok:
        raise ValueError(note)


def inputs():
    # Re-read actual paired contrasts and check the ordered transfers.
    info = json.loads((pack.VIEW / "chart.json").read_bytes())
    meta = json.loads((pack.VIEW / "hashes.json").read_bytes())
    cohort = meta["cases"]["original"]
    require(cohort["key"] == "L3-1643001" and len(info["faces"]) == 1280, "wrong run")
    seals = {s["receiver"]: s["seal"] for s in cohort["seals"]}
    require(all(seals[k] == t for k, t in [(394, 893), (397, 894), (440, 892)]), "seal")
    require(len({s["active_sha256"] for s in cohort["seals"]}) == 1, "different tapes")
    chord, stops = bound.trip(info)
    require(chord >= float(CHORD), "chord")
    rows = read.report()
    require(set(rows) == {"54", "55"}, "wrong periods")
    periods = {}
    for t, row in rows.items():
        m = row["measurement"]
        require(m["site"] == 394 and len(m["d"]) == 2, "calibration site or channels")
        require(
            all(abs(F(v) - F(1, 3)) <= MARGIN for v in [m["force"], *m["d"]]),
            "coefficient outside margin",
        )
        periods[t] = dict(b=m["force"], d=m["d"])
    return dict(
        run=cohort["key"],
        manifest_sha256=meta["manifest"],
        comparison_arms=len(meta["cases"]),
        seals=seals,
        steps=periods,
        margin=float(MARGIN),
        path=stops,
        chord=chord,
    )


def quartic():
    """Rational coefficients in ascending powers of v = u - 98.55."""
    c2 = CHORD**2
    slope = (A + 1 / A) * Q_HI
    p = [
        Z * (c2 * SHIFT**2 + 2) + LOG_FLOOR - slope * SHIFT,
        2 * Z * c2 * SHIFT - slope,
        Z * c2,
    ]
    q = [c2 * SHIFT**2 + F("1.99"), 2 * c2 * SHIFT, c2]
    w = [F(0)] * 5
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            w[i + j] += x * y
    w[0] -= Z + 1 / Z
    return w


def certificate():
    # Outward bounds on q from the independent margins on b and d.
    unit2 = [
        8 * p * r / 1280
        for p, r in [(F("3.14159"), F("1.73205")), (F("3.141593"), F("1.732051"))]
    ]
    require(Q_LO**2 < unit2[0] * (F(1, 3) - MARGIN) ** 2, "lower action")
    require(Q_HI**2 > unit2[1] * (F(1, 3) + MARGIN) ** 2, "upper action")
    ln2 = F("0.6931471803")
    require((75 * CHORD) ** 3 > 2**10 and 20 * ln2 > 3 * Q_HI * 75, "u cutoff")
    require(75 * Q_LO > A and (75 * CHORD) ** 2 > 100 and Z * 100 > 2, "clip")
    r = F("1.0017096")
    require(r**64 >= 32 * Z and 10 * ln2 - 128 * (r - 1) >= LOG_FLOOR, "log")
    w = quartic()
    # v ≥ -24. Pair the linear and cubic terms with constant and quadratic.
    slack = [w[0] - 24 * w[1], w[2] - 24 * w[3], w[4]]
    require(SHIFT <= 75 + 24 and min(w[1], w[3], *slack) > 0, "quartic")
    return dict(
        chord_floor=float(CHORD),
        normalized_cost=[float(Q_LO), float(Q_HI)],
        multiplier=float(A),
        z=float(Z),
        shift=float(SHIFT),
        shifted_quartic=list(map(float, w)),
        even_lower_polynomial=list(map(float, slack)),
        strict_bound_exact=str((A / Z) ** 2),
        strict_bound=float((A / Z) ** 2),
    )


def profile(chord):
    """Numerical near-saturation control for only the reduced inequalities."""
    u, y = 98.55, 183.142
    low, a = 4.4237653581, 1.4422774292
    require(1 < a * low < y and (chord * u) ** 2 + 2 < y + 1 / y, "profile flight")
    length = log(y / (a * low))
    scale = u * sqrt(8 * pi * sqrt(3) / 1280)
    b = (low + (length - 1) / a) / scale
    d = (a * (length + 1) - 1 / low) / scale
    require(max(abs(b - 1 / 3), abs(d - 1 / 3)) < float(MARGIN), "profile step")
    return dict(
        u=u,
        y=y,
        low=low,
        multiplier=a,
        b=[b, d],
        d=[d, b],
        variation=(y / low) ** 2,
        chord_cap=(sqrt(y) - 1 / sqrt(y)) / u,
    )


def report():
    trip = inputs()
    return dict(
        measurements=trip,
        bound=certificate(),
        reduced_control=profile(trip["chord"]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
