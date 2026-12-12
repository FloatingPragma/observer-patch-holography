"""One radar clock, one freely moving reflector, no direction measurements."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

from mpmath import iv, mp

from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "comoving_echo/results.json"
DIGEST = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
GRID = 1000000
iv.dps = 36
mp.dps = 50


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sh(v):
    return (iv.exp(v) - iv.exp(-v)) / 2


def triple(traces, ids):
    """Monotone upper envelope for the ratio of endpoint support to middle norm."""
    (si, ri), (sj, rj), (sk, rk) = [traces[i] for i in ids]
    require(ri.b < sj.a and rj.b < sk.a, "Not disjoint")
    # A timelike interpolated range changes slower than the midpoint.
    # Widen both outer echoes and narrow the middle one (see README).
    u, x = (ri.b + si.a) / 2, (ri.b - si.a) / 2
    v, y = (rj.a + sj.b) / 2, (rj.a - sj.b) / 2
    w, z = (rk.b + sk.a) / 2, (rk.b - sk.a) / 2
    a, b, d = v - u, w - v, w - u
    require(y.a > 0 and a.a > 0 and b.a > 0, "Gaps unresolved")
    # For each term, denominator pair (d, y) weakly majorizes the
    # numerator pair. This certifies the full upper tail analytically.
    for length, arm in ((b.b, x.b), (a.b, z.b)):
        require(
            d.a > max(arm, length) and d.a + y.a > arm + length,
            "Gap certificate does not apply",
        )

    def ratio(n):
        h = iv.mpf(n) / GRID
        return (sh(h * b.b) * sh(h * x.b) + sh(h * a.b) * sh(h * z.b)) / (
            sh(h * d.a) * sh(h * y.a)
        )

    lo, hi = 0, GRID
    require(ratio(hi).b < 1, "Range not bracketed")
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if ratio(mid).b < 1:
            hi = mid
        else:
            lo = mid
    require(lo > 0 and ratio(lo).a >= 1 and ratio(hi).b < 1, "Grid unresolved")
    return dict(
        indices=[i + 1 for i in ids],
        excludes_from=hi / GRID,
        ratio_upper=math.nextafter(float(ratio(hi).b), math.inf),
    )


def panel(counts, copies, duty, marks):
    phases = unwrap_clicks(counts, copies)
    require(
        all(0.016546 < b - a < math.pi - 0.016546 for a, b in zip(phases, phases[1:])),
        "Hand winding ambiguous",
    )
    pad = iv.mpf(["-0.008273", "0.008273"])
    dates = [(iv.mpf(str(x)) + pad) / duty for x in phases]
    points = [(dates[s], dates[r]) for s, _, r in marks]
    require(
        len({i for s, _, r in marks for i in (s, r)}) == 14, "Shared clock endpoint"
    )
    # A simultaneous witness for all echoes under one choice of duration.
    require(
        all(r.a - s.b < iv.mpf("1.448") < r.b - s.a for s, r in points),
        "Stationary alternative no longer certified",
    )
    trials = [triple(points, ids) for ids in combinations(range(7), 3)]
    return dict(
        pulses=duty,
        flat_half_time_witness=0.724,
        triples=len(trials),
        first_middle_last=next(t for t in trials if t["indices"] == [1, 4, 7]),
        strongest=min(trials, key=lambda t: t["excludes_from"]),
    )


def score(xs, h, step=1):
    """Increasing half-times, equally spaced midpoints. Score 1 is necessary."""
    require(len(xs) == 4 and all(0 < a < b for a, b in zip(xs, xs[1:])), "Range order")
    require(2 * xs[-1] <= step and h >= 0, "Outside uniqueness domain")
    a, b, c, d = [mp.sinh(h * x) ** 2 if h else x**2 for x in xs]
    return (d - c + b - a) / (2 * (c - b) * mp.cosh(2 * h * step))


def recover(xs, step=1):
    f = score(xs, 0, step)
    if abs(f - 1) < mp.mpf("1e-43"):
        return mp.mpf(0)
    require(f > 1, "No positive candidate")
    lo, hi = mp.mpf(0), mp.mpf(1) / step
    while score(xs, hi, step) > 1:
        hi *= 2
    for _ in range(140):
        mid = (lo + hi) / 2
        if score(xs, mid, step) > 1:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def predict(xs, h, step=1):
    a, b, c = [mp.sinh(h * x) ** 2 if h else x**2 for x in xs[1:4]]
    y = c + 2 * mp.cosh(2 * h * step) * (c - b) - (b - a)
    return mp.asinh(mp.sqrt(y)) / h if h else mp.sqrt(y)


def synthetic():
    h = mp.log(2)
    raw = [
        mp.asinh(mp.sqrt(mp.cosh(h * i) ** 2 + mp.sinh(h * i) ** 2) / 32) / h
        for i in range(5)
    ]
    # Straight motion at speed 1/16 with impact parameter 1/16.
    flat = [mp.sqrt(1 + i * i) / 16 for i in range(5)]
    fit = {}
    for title, data, true in [("oblique", raw, h), ("flat", flat, 0)]:
        known = data[:4]
        value = recover(known)
        held = predict(known, value)
        require(abs(value - true) < mp.mpf("1e-39"), "Inversion")
        require(abs(held - data[4]) < mp.mpf("1e-39"), "Fifth prediction")
        require(abs(held - (data[4] + mp.mpf("0.01"))) > mp.mpf("0.009"), "Blind")
        fit[title] = dict(
            half_times=[float(x) for x in data],
            score_at_zero=float(score(known, 0)),
            rate=float(value),
            fifth_prediction=float(held),
        )
    # Any radial trajectory must obey the signed second-order recurrence.
    x, y, z = [mp.sinh(h * s) for s in raw[:3]]
    residuals = [
        abs(x + a * z - 2 * b * mp.cosh(h) * y) for a in (-1, 1) for b in (-1, 1)
    ]
    require(min(residuals) > mp.mpf("0.001"), "Radial path allowed")
    a, b, c = [v**2 for v in raw[:3]]
    v2 = (c - 2 * b + a) / 2
    cross = (b - a - v2) / 2
    require(0 < v2 < 1 and a * v2 > cross**2, "No flat mimic")
    mimic = mp.sqrt(a + 6 * cross + 9 * v2)
    require(abs(mimic - raw[3]) > mp.mpf("0.05"), "Fourth failed")
    fit["flat_mimic"] = dict(
        speed_squared=float(v2),
        position_dot_velocity=float(cross),
        fourth_prediction=float(mimic),
    )
    fit["minimum_radial_residual"] = float(min(residuals))
    return fit


def reduce_records(raw):
    require(sha256(raw).hexdigest() == DIGEST, "Clock receipt changed")
    data = json.loads(raw)
    copies = data["clock_trials_per_quadrature"]
    n = sum(
        2 * len(a)
        for r in data["runs"].values()
        for a in [*r["hand_clicks"], r["remote_hand_clicks"]]
    )
    err = math.sqrt(math.log(2 * n / 0.01) / (2 * copies))
    angle = math.asin(math.sqrt(2) * err * 4 * math.sqrt(3))
    require(n == 780 and angle < 0.008273, "Simultaneous allowance")
    results = {}
    for name, r in data["runs"].items():
        (route,) = (a for a in r["routes"] if a["slot"] == 0)
        marks = route["challenges"]
        require(len(marks) == 7, "Need all seven echoes")
        results[name] = dict(
            manifest_sha256=r["manifest_sha256"],
            receiver=r["receiver"],
            beacon=route["beacon"],
            challenges=marks,
            panels=[
                panel(a, copies, j, marks) for j, a in enumerate(r["hand_clicks"], 1)
            ],
        )
    return dict(
        release=data["release"],
        input_sha256=DIGEST,
        simulated_simultaneous_coverage=0.99,
        frequency_count=n,
        grid_denominator=GRID,
        observations=results,
        synthetic=synthetic(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(reduce_records(DATA.read_bytes()), indent=2) + "\n"
    dest = HERE / "receipt.json"
    if args.write:
        dest.write_text(result)
    elif result != dest.read_text():
        raise SystemExit("Echo receipt changed")
    print("Checked seven reports for each of four panels and both synthetic controls.")
