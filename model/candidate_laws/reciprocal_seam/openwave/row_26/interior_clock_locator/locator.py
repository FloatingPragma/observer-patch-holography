"""Survey an interior comparison station without using its clock-rate reading."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import atan, exp, isqrt, sqrt, tan
from pathlib import Path

import numpy as np
from scipy.integrate import quad
import sympy as sp

from ...receipts import matches, matches_records
from ..guard_reconstruction.sphere_transfer import DEFAULT, MANIFESTS, mounted_rows
from ..paired_clock_chart.geometry import CHART, CENTRE, SCALE
from ..rim_capacity.acquire import POSITIONS, enrolled_graph
from ..shell_mass.spacetime import read as read_spacetime
from ..signed_loop import require

HERE = Path(__file__).resolve().parent
LO, HI = Q(999999, 10**6), Q(1000001, 10**6)
LAPSE_MIN = Q(9999, 10000)
SUPPORT = Q(1, 2)
CAP = Q(4, 10000)
CLOCK_MARK_SEPARATION = 40000
RANGE_TICK = Q(1, 10**7)
CLOCK_TICK = Q(1, 32)


def norm2(v):
    return sum(z * z for z in v)


def root(x, unit=10**10):
    require(x >= 0, "Negative squared length")
    q = Q(x) * unit**2
    lower = isqrt(q.numerator // q.denominator)
    return Q(lower, unit), Q(lower + 1, unit)


def position(row):
    return tuple(Q(a - b, SCALE) for a, b in zip(row[3:], CENTRE, strict=True))


def archive_windows(order, chart):
    times = {
        tuple(e): int(mask, 16)
        for e, mask in zip(order["events"], order["ancestry_hex"], strict=True)
    }
    indices = {tuple(e): k for k, e in enumerate(order["events"])}
    p = {tuple(row[:2]): (Q(row[2], SCALE), position(row)) for row in chart}
    require(
        len(times) == 135 and len(p) == 98 and p.keys() <= times.keys(),
        "Changed validated causal domain",
    )
    require(
        all(norm2(b) > SUPPORT**2 for _, b in p.values()),
        "An archived chart point is already inside",
    )

    def prior(a, b):
        return bool(times[b] & (1 << indices[a]))

    ranges = {}
    for event, (t, x) in p.items():
        d_lo, d_hi = root(norm2(x))
        ranges[event] = (t, LO * (d_lo - SUPPORT), HI * (d_hi + SUPPORT) / LAPSE_MIN)
    result = []
    for event in sorted(times.keys() - p.keys()):
        positive_lower, positive_upper, full_lower, full_upper = [], [], [], []
        for other, (t, near, far) in ranges.items():
            if prior(other, event):
                positive_lower.append((t + near, other))
            elif prior(event, other):
                positive_upper.append((t - near, other))
            else:
                full_lower.append((t - far, other))
                full_upper.append((t + far, other))

        def check(lower, upper):
            a = max(lower) if lower else None
            b = min(upper) if upper else None
            return dict(
                blocked=bool(a and b and a[0] > b[0]),
                lower=[str(a[0]), a[1]] if a else None,
                upper=[str(b[0]), b[1]] if b else None,
                incompatible_gap=str(a[0] - b[0]) if a and b and a[0] > b[0] else None,
            )

        result.append(
            dict(
                record=event,
                witnessed_only=check(positive_lower, positive_upper),
                faithful_order=check(
                    positive_lower + full_lower, positive_upper + full_upper
                ),
            )
        )
    require(
        sum(x["witnessed_only"]["blocked"] for x in result) == 30
        and all(x["faithful_order"]["blocked"] for x in result),
        "An additional archived event can now supply a target",
    )
    return result


def landmarks(chart):
    options = {r[0]: position(r) for r in chart if r[1] == 0}
    require(len(options) == len(POSITIONS), "Changed calibration candidate set")
    ordered = list(combinations(sorted(options), 4))
    best, points, inv = None, None, None
    highest = Q(0)
    for seed in ordered:
        a = [options[i] for i in seed]
        rows = [[2 * (a[i][j] - a[0][j]) for j in range(3)] for i in (1, 2, 3)]
        m = sp.Matrix(rows)
        det = abs(Q(m.det()))
        if det > highest:
            highest, best, points, inv = det, seed, a, m
    require(best and highest > 0, "No independent transverse ranges")
    held = min(set(options) - set(best))
    return (*best, held), [*points, options[held]], inv.inv()


def observed(value, tick):
    """Two-tick enclosure for an independently sampled, quantized receipt."""
    k = round(value / float(tick))
    return (k - 2) * tick, (k + 2) * tick


def radius_box(box):
    lows, highs = [], []
    for a, b in box:
        lows.append(Q(0) if a <= 0 <= b else min(abs(a), abs(b)))
        highs.append(max(abs(a), abs(b)))
    r0 = root(norm2(lows))[0]
    r1 = root(norm2(highs))[1]
    return LO * r0, HI * r1


def axis_box(points, inverse, echo):
    # Echo times use the fixed external anchor hand. Within the tested
    # metric class, the straight route incurs at most one interior diameter
    # of extra optical travel. Any path has its spatial lower bound.
    extra = HI * (1 / LAPSE_MIN - 1) * 2 * SUPPORT
    ds = []
    for low, high in echo:
        ds.append((max(Q(0), (low / 2 - extra) / HI) ** 2, (high / (2 * LO)) ** 2))
    d0, d1 = ds[0]
    binary = []
    for i, (low, high) in enumerate(ds[1:4], 1):
        offset = norm2(points[i]) - norm2(points[0])
        binary.append((d0 - high + offset, d1 - low + offset))

    def bounds(weights):
        columns = [
            sorted((Q(w) * a, Q(w) * b))
            for w, (a, b) in zip(weights, binary, strict=True)
        ]
        return tuple(map(sum, zip(*columns, strict=True)))

    box = [bounds(inverse.row(j)) for j in range(3)]
    return box, ds[4]


def held_pass(box, anchor, held_sq):
    lows, highs = [], []
    for (a, b), v in zip(box, anchor, strict=True):
        a, b = a - v, b - v
        lows.append(0 if a <= 0 <= b else min(abs(a), abs(b)))
        highs.append(max(abs(a), abs(b)))
    return max(norm2(lows), held_sq[0]) <= min(norm2(highs), held_sq[1])


def survey(chart, reference):
    ids, points, inverse = landmarks(chart)
    R = reference["reference_radius"]
    k = reference["stereographic_k"]
    C = reference["central_length_scale"]
    require(
        Q(str(C)) <= HI and Q(str(C / (1 + 4 * k))) >= LO,
        "Curve factor leaves certified envelope",
    )
    require(
        all(norm2(v) < (2 * R) ** 2 for v in points),
        "The explicit guide would exit the test region",
    )

    def proper_radius(r):
        return C * R / sqrt(k) * atan(r * sqrt(k) / R)

    def lapse(r, curved):
        if not curved or r >= float(SUPPORT):
            return 1.0
        s = proper_radius(r)
        t = max(0, (r - 0.3) / (0.5 - 0.3))
        if t == 0:
            cut = 1.0
        else:
            tail = exp(-1 / (1 - t))
            cut = tail / (exp(-1 / t) + tail)
        v = 1 - float(CAP) * s * s * cut
        require(v >= float(LAPSE_MIN), "Lapse violates the declared calibration domain")
        return v

    def flight(a, b, curved):
        # A reciprocal controlled straight optical guide supplies this
        # acquisition. Free earliest returns obey the same decoder bounds.
        origin = np.array(a, dtype=float)
        v = np.array(b, dtype=float) - origin
        D = float(np.linalg.norm(v))
        require(D > 0, "Clock and anchor coincide")
        q = float(np.dot(origin, v))
        U = float(np.dot(origin, origin))
        D2 = D * D
        intervals = []
        for r in (0.3, 0.5):
            discriminant = q * q - D2 * (U - r * r)
            if discriminant > 0:
                intervals.extend(
                    t
                    for t in (
                        (-q - sqrt(discriminant)) / D2,
                        (-q + sqrt(discriminant)) / D2,
                    )
                    if 0 < t < 1
                )

        def slowness(t):
            r = float(np.linalg.norm(origin + t * v))
            return C / (1 + k * (r / R) ** 2) / lapse(r, curved)

        val, err = quad(
            slowness, 0, 1, points=sorted(intervals), epsabs=1e-13, epsrel=1e-13
        )
        require(D * err < 1e-8, "Synthetic guide integration exceeded range rounding")
        return D * val

    def emit_at(calibration, x, curved):
        r = sqrt(float(norm2(x)))
        offset = flight(calibration, x, curved)
        rate = lapse(r, curved)
        first = rate * offset
        last = rate * (offset + CLOCK_MARK_SEPARATION)
        return observed(last - first, CLOCK_TICK)

    arms = {}
    radius = R / sqrt(k) * tan(0.25 * sqrt(k) / (C * R))
    targets = {"centre": (0, 0, 0), "quarter": (radius, 0, 0)}
    for curved in (False, True):
        boxes = {}
        elapsed = {}
        geometry = {}
        for site, x in targets.items():
            echo = [observed(2 * flight(a, x, curved), RANGE_TICK) for a in points]
            box, held = axis_box(points, inverse, echo)
            require(
                held_pass(box, points[-1], held), "Held survey fails the reconstruction"
            )
            _, wrong = axis_box(
                points, inverse, [*echo[:4], tuple(z + Q(1, 10) for z in echo[-1])]
            )
            require(
                not held_pass(box, points[-1], wrong),
                "Held survey cannot reject a deliberately shifted return",
            )
            require(
                all(
                    float(a) <= z <= float(b) for (a, b), z in zip(box, x, strict=True)
                ),
                "Survey misses planted station",
            )
            boxes[site] = radius_box(box)
            elapsed[site] = emit_at(points[0], x, curved)
            geometry[site] = dict(
                echo_outward=[list(map(str, p)) for p in echo],
                position_box=[[float(v) for v in p] for p in box],
                proper_radius_box=[float(v) for v in boxes[site]],
            )
        outside = emit_at(points[0], points[-1], curved)
        c, q = elapsed["centre"], elapsed["quarter"]
        ratio = (q[0] / c[1], q[1] / c[0])
        witness = (outside[0] / c[1], outside[1] / c[0])
        require(
            witness[0] <= 1 <= witness[1],
            "Outside hand missed the common clock reference",
        )
        require(
            boxes["quarter"][1] < Q(3, 10) * LO,
            "Survey does not resolve the core clock profile",
        )
        ca, cb = boxes["centre"]
        qa, qb = boxes["quarter"]
        expect = (
            (
                (1 - CAP * qb * qb) / (1 - CAP * ca * ca),
                (1 - CAP * qa * qa) / (1 - CAP * cb * cb),
            )
            if curved
            else (Q(1), Q(1))
        )
        require(
            max(expect[0], ratio[0]) <= min(expect[1], ratio[1]),
            "Held clock does not match the surveyed geometry",
        )
        require(
            ratio[1] < 1 if curved else ratio[0] <= 1 <= ratio[1],
            "Clock readers cannot resolve the prescribed comparison",
        )
        arms["slow_interior" if curved else "uniform"] = dict(
            survey=geometry,
            elapsed_intervals={a: list(map(str, z)) for a, z in elapsed.items()},
            quarter_over_centre=list(map(float, ratio)),
            surveyed_prediction=list(map(float, expect)),
            held_outside_over_centre=list(map(float, witness)),
        )
    return dict(
        scope="Synthetic stationed clocks and straight optical guides on the supplied charts",
        anchor_owners_with_held_last=ids,
        mark_spacing=CLOCK_MARK_SEPARATION,
        arms=arms,
    )


def experiment(archive):
    raw = CHART.read_bytes()
    chart = json.loads(raw)
    source = json.loads((CHART.parent / "readings.json").read_text())["source"]
    fixed = source["spacetime"]
    checked = []
    for cut in (3000, 7904):
        row = mounted_rows(archive, cut)
        fresh = read_spacetime(row, enrolled_graph(row), source["cuts"][0]["region"])
        require(
            matches_records(fresh["native_135_order"], fixed["native_135_order"]),
            "Mounted causal order differs from the deposited witness",
        )
        checked.append(archive_windows(fresh["native_135_order"], chart))
    require(
        checked[0] == checked[1], "Different placement conclusion across Level 202 cuts"
    )
    return dict(
        chart_sha256=sha256(raw).hexdigest(),
        manifests=MANIFESTS,
        order_window_by_event=checked[0],
        centres_qualified_in_archive=0,
        artificial_survey=survey(
            chart, fixed["chart_98"]["constant_curvature_witness"]
        ),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=DEFAULT)
    options = ap.add_mutually_exclusive_group(required=True)
    options.add_argument("--write", action="store_true")
    options.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    result = experiment(args.archive)
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        require(matches(path, result), "Interior clock receipt changed")
    print("Placement audit:", len(result["order_window_by_event"]), "events")
    for key, arm in result["artificial_survey"]["arms"].items():
        print(
            key,
            arm["quarter_over_centre"],
            arm["survey"]["quarter"]["proper_radius_box"],
        )
