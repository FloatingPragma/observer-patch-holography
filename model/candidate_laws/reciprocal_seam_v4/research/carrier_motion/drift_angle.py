"""Recover the paired ruler from unturned comparisons on disjoint sightings."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, pi, sqrt

import numpy as np

from . import birth_paths as paths
from . import birth_track as track
from . import opening
from .registration import HERE, digest
from .seam_ranges import TWO, ZERO, Box

PILOT = HERE / "free_pair.json"
NAMES = "ABCDE"
SITES = ["".join(x) for x in combinations(NAMES, 2)]
# In this order the first five comparisons join successive legs
# AC,BE,AD,CE,BD,AC. Each remaining row introduces one new leg.
ROWS = ["AB CE", "AB DE", "AC DE", "BC DE", "AB CD", "AC BE", "AC BD", "AD BE", "BD CE"]
LOOP = ["AC", "BE", "AD", "CE", "BD"]
TAIL = ["AB", "CD", "DE", "BC"]
RADIUS = Q(1, 10**10)
EXTRA = "AB EC"
TICKS = 2**20
THRESHOLD = Q(1, 1000)
NOISE = Q(1, 100000)


def const(x):
    return Box(Q(x), Q(x))


def key(x, y):
    return "".join(sorted((x, y)))


def center(b):
    return float((b.lo + b.hi) / 2)


def legs(row):
    x, y = row.split()
    return [key(i, j) for i, j in zip(x, y, strict=True)]


def delay(raw, digits, row):
    """Return a+b from a single complex ratio. No use of either arm label."""
    i, j = map(SITES.index, row.split())

    def read(t, q):
        z = Q(raw[t][i][j][q], digits)
        return Box.around(z - RADIUS, z + RADIUS)

    # The simultaneous gain is real positive in this calibration.
    f, x, y = read(0, 0), read(1, 0), read(1, 1)
    if not read(0, 1).lo <= 0 <= read(0, 1).hi or f.lo <= 0:
        raise ValueError("Gain")
    # Real and imaginary parts of ((F0/F2)^2-1) times |F2|^4.
    r = f.square() * (x.square() - y.square()) - (x.square() + y.square()).square()
    i2 = ZERO - TWO * f.square() * x * y
    den = ZERO - i2 - const(3) * r
    if den.lo <= 0:
        raise ValueError("Unresolved ratio")
    return const(12) * (const(3) * i2 - r) / den - const(14)


def infer(rows):
    chain = [rows[row] for row in ROWS[:5]]
    d = {}
    for i, x in enumerate(LOOP):
        a, b, c, e, f = chain[i:] + chain[:i]
        d[x] = (a - b + c - e + f) / TWO
    for row, new in zip(ROWS[5:], TAIL, strict=True):
        (other,) = set(legs(row)) - {new}
        d[new] = rows[row] - d[other]
    if min(v.lo for v in d.values()) <= 0:
        raise ValueError("Unresolved nonzero leg")

    if EXTRA in rows:
        d["AE"] = rows[EXTRA] - d["BC"]
        if d["AE"].lo <= 0:
            raise ValueError("Unresolved AE")
        return d, {}

    # The B,C,D triangle. Project A and E without a dimension assumption.
    def dot(x, y):
        return (d[key("B", x)] + d[key("B", y)] - d[key(x, y)]) / TWO

    a, b, c = d["BC"], dot("C", "D"), d["BD"]
    det = a * c - b.square()
    if det.lo <= 0:
        raise ValueError("Unresolved BCD triangle")

    def proj(x, y):
        p, q, r, s = dot(x, "C"), dot(x, "D"), dot(y, "C"), dot(y, "D")
        return (c * p * r + a * q * s - b * (p * s + q * r)) / det

    residual = {x: d[key("B", x)] - proj(x, x) for x in "AE"}
    if min(v.hi for v in residual.values()) < 0:
        raise ValueError("Inconsistent Euclidean distances")
    cap = Box(Q(0), residual["A"].hi * residual["E"].hi).root().hi
    d["AE"] = d["AB"] + d["BE"] - TWO * proj("A", "E") + TWO * Box(-cap, cap)
    if d["AE"].lo <= 0:
        raise ValueError("Unresolved closing leg")
    return d, {
        "det_BCD": det.export(),
        "height_square": {x: v.export() for x, v in residual.items()},
    }


def frame(d):
    def leg(x, y):
        return ZERO if x == y else d[key(x, y)]

    frame = np.zeros((10, 10))
    error = 0
    result = {}
    for i, j in combinations(range(10), 2):
        x, y = SITES[i], SITES[j]
        a, b = x
        c, e = y
        p = leg(a, c) + leg(b, e)
        q = leg(a, e) + leg(b, c)
        product = (d[x] * d[y]).root()
        r = (p + q - TWO * product) / const(4)
        cosine = (q - p) / (TWO * product)
        if r.lo <= 0 or cosine.lo > 1 or cosine.hi < -1:
            raise ValueError("Unresolved sighting")
        frame[i, j] = frame[j, i] = center(r)
        error = max(error, float((r.hi - r.lo) / 2))
        result[f"{x} {y}"] = {
            "range2": r.export(),
            "cosine": cosine.export(),
            "direct": p.export(),
            "cross": q.export(),
        }
    return frame, error, result


def events(marks):
    # The two alphabets are independently decoded through stocks and Gauss.
    totals = []
    branches = []
    for i, panel in enumerate(marks["panels"]):
        alphabet = [
            "".join(NAMES[k] for k in paths.decode(v, i == 0))
            for v in panel["alphabet"]
        ]
        assert len(set(alphabet)) == 20
        counts = Counter()
        branch = 0
        assert {(c["from"], c["to"]) for c in panel["clocks"]} == {
            (74, 25),
            (25, 98),
            (98, 31),
        }
        for record in panel["reports"]:
            seq = dict(record["links"])
            counts[alphabet[seq[98]] + " " + alphabet[seq[31]]] += record["copies"]
            history = ["".join(sorted(alphabet[seq[k]])) for k in (74, 25, 98, 31)]
            if history == ["BC", "AD", "AC", "AE"]:
                branch += record["copies"]
        branches.append(branch)
        assert sum(counts.values()) == marks["trials"]
        totals.append(counts)
    assert totals[0] == totals[1]
    select = {x: totals[0][x] for x in [*ROWS, EXTRA]}
    if min(select.values()) <= 0:
        raise ValueError("Missing ordered transition")
    assert branches[0] == branches[1] > 0
    return select, branches[0]


def tetrahedron(details):
    def distance(x, y):
        a, b = details[" ".join(sorted([x, y]))]["range2"]
        return Box(Q(str(a)), Q(str(b)))

    def dot(x, y):
        return (distance("BC", x) + distance("BC", y) - distance(x, y)) / TWO

    a, b, c = [distance("BC", x) for x in ("AD", "AC", "AE")]
    u, v, w = [dot(x, y) for x, y in combinations(("AD", "AC", "AE"), 2)]
    det = a * b * c + TWO * u * v * w - a * w.square() - b * v.square() - c * u.square()
    if det.lo <= 0:
        raise ValueError("Unresolved third direction")
    return det.root().export()


def triggers(survey, cohorts):
    # Evaluate the same cumulative retarded means with exact rational
    # arithmetic on the displayed pilots. Output one index per cohort.
    pilots = [[Q(str(x)) / 2 for x in v] for v in survey["signed_pilots"]]

    def first(k, gain):
        u, v = map(NAMES.index, k)
        a = sum(sum(z) ** 2 for z in zip(*pilots[u:v], strict=True))
        t = (a + (THRESHOLD / gain) ** 2) * TICKS**2
        return 1 + isqrt(t.numerator // t.denominator)

    out = {}
    for i, row in enumerate(cohorts):
        out[row] = sum(
            first(k, Q(4 + (i + j) % 5, 4)) ** 2 for j, k in enumerate(legs(row))
        )
    return out


def bound(n):
    # At the preceding bins the true cumulative readings are below
    # threshold+noise. At each trigger they are strictly positive.
    if n < 2:
        raise ValueError("Empty gate")
    hi = Q(n, TICKS**2)
    lo = hi - Q(2 * (isqrt(2 * n) + 1) - 2, TICKS**2) - 2 * (THRESHOLD + NOISE) ** 2
    return Box.around(max(Q(0), lo), hi)


def causal(pilot, marks, surf, colour, beat):
    seen, count = events(marks)
    read = triggers(pilot, seen)
    rows = {x: bound(v) for x, v in read.items()}
    d, _ = infer(rows)
    r, eps, details = frame(d)
    control, _ = audit(pilot, d, r, details)
    return {
        "cohorts_last_interval": seen,
        "BC_AD_AC_AE": {
            "copies": count,
            "trials": marks["trials"],
            "six_volume": tetrahedron(details),
        },
        "label_blind_AE": (rows["AB CE"] - d["BC"]).export(),
        "bin_squares": read,
        "ticks": TICKS,
        "threshold": float(THRESHOLD),
        "reading_error": float(NOISE),
        "legs": {x: v.export() for x, v in d.items()},
        "square_error": eps,
        "controls": control,
        "field": field(surf, r, eps, colour, beat),
        "BC_AD": details["AD BC"],
        "opposite_control": mirror(surf, d, details),
        "BD_CE": details["BD CE"],
    }


def audit(survey, d, r, details):
    # Numerical holdouts on the independent signed pilot table.
    # Keep all material and angular calibration outside the inverse.
    aperture = np.vstack((np.zeros(12), np.cumsum(survey["signed_pilots"], axis=0))) / 2

    def span(x, y):
        v = aperture[NAMES.index(x)] - aperture[NAMES.index(y)]
        return float(v @ v)

    for x in SITES:
        assert float(d[x].lo) <= span(*x) <= float(d[x].hi)
    point = track.pilot_frame()
    truth = ((point[:, None] - point) ** 2).sum(-1)
    later = {}
    wrong = 0
    closest = 0
    residual = 0
    for row, item in details.items():
        i, j = map(SITES.index, row.split())
        a, b = SITES[i]
        c, e = SITES[j]
        x, y, z, t = span(a, c), span(b, e), span(a, e), span(b, c)
        assert item["direct"][0] <= x + y <= item["direct"][1]
        assert item["cross"][0] <= z + t <= item["cross"][1]
        assert item["range2"][0] <= truth[i, j] <= item["range2"][1]
        wrong += int(item["direct"][0] / 2 > item["range2"][1])
        closest += int(min(item["direct"][0], item["cross"][0]) / 2 > item["range2"][1])
        later[row] = sqrt(min(max(x, y), max(z, t)) / truth[i, j])
        residual = max(residual, abs(truth[i, j] - r[i, j]))
    return {
        "direct_rejected": wrong,
        "shorter_rejected": closest,
        "worst_best_wait": max(later, key=later.get),
        "wait_factor": max(later.values()),
        "colour_range2_error": residual,
    }, span


def gates(span, details):
    # Existing planar impulse law, evaluated on the withheld pilot table.
    # Compare upper-end bin products for every direct and crossed assignment.
    ticks = 4096
    gap = 0
    margin = 0
    misses = 0
    tests = 0
    for row, item in details.items():
        x, y = row.split()
        for mode, rx in (("direct", y), ("cross", y[::-1])):
            a, b = [span(i, j) for i, j in zip(x, rx, strict=True)]
            lo, hi = item[mode]
            for offset in (-0.25, 0.25, 1):
                s = round(8 * (lo + hi)) / 16 + offset
                if s <= 0:
                    continue
                # j is the largest admissible second bin for each first bin.
                n = int(s * ticks**2)
                k = np.arange(int(sqrt(n)) + 1, dtype=np.int64)
                j = np.sqrt(n - k[1:] ** 2).astype(np.int64)
                assert np.all((j + 1) ** 2 + k[1:] ** 2 > n) and np.all(
                    j**2 + k[1:] ** 2 <= n
                )
                dx = np.diff(np.sqrt(np.maximum((k / ticks) ** 2 - a, 0)))
                v = np.sqrt(np.maximum((j / ticks) ** 2 - b, 0))
                value = 4 / pi * float(dx @ v)
                eps = 2 * sqrt(2 * s) / ticks + 2 / ticks**2
                assert max(0, s - hi) - eps - 1e-10 <= value <= max(0, s - lo) + 1e-10
                gap = max(gap, abs(value - max(0, s - (lo + hi) / 2)))
                margin = max(margin, eps + (hi - lo) / 2)
                tests += 1
                # An aligned direct assignment would open at twice the paired square.
                if (
                    mode == "direct"
                    and offset == -0.25
                    and value == 0
                    and s > 2 * item["range2"][1] + eps
                ):
                    misses += 1
    return {
        "tests": tests,
        "ticks": ticks,
        "max_gap": gap,
        "max_limit": margin,
        "false_early_fronts": misses,
    }


def mirror(surf, d, details):
    """The simultaneous held standard distinguishes two side assignments."""
    gaps = {}
    zero = surf["probes"]["turned"][0]
    for row, item in details.items():
        x, y = row.split()
        i, j = SITES.index(x), SITES.index(y)
        lower = Q(str(item["range2"][0])) + (d[x] * d[y]).root().lo
        reading = Q(zero[i][j][0], surf["digits"])
        gaps[row] = reading - RADIUS - 9 / (9 + lower)
    if min(gaps.values()) <= 0:
        raise ValueError("Unresolved relative normal")
    return {
        "different": len(gaps),
        "least_margin": float(min(gaps.values())),
        "closest": min(gaps, key=gaps.get),
    }


def field(surf, r, error, colour, beat):
    z = track.signal(surf["probes"]["turned"], surf["digits"])
    h = np.asarray(surf["lags"])[:, None, None]
    pred = 9 / ((3 + 1j * h) ** 2 + r)
    raw = track.signal(surf["probes"]["raw"], surf["digits"])
    # |d/dQ| <= 1/9 on these three lags at nonnegative squared ranges.
    field_error = error / 9 + track.WAVE
    assert abs(z - pred).max() <= field_error
    panels = []
    for panel, clock in zip(colour["panels"], beat["panels"], strict=True):
        assert panel["home"] == clock["home"]
        order = track.beat.read(clock, beat)["order"]
        p, R, info = track.recover(panel, colour["shots"], order, "ignored")
        assert not info["reserve_failures"]
        moving = {
            q["tag"]: track.signal(q["reading"], surf["digits"]) for q in surf["moving"]
        }
        ref = np.stack([moving[k] for k in order])
        op = pred[2, track.LIFT]
        val = p @ op
        err = 2 * track.EPS * np.linalg.norm(op.T @ R, np.inf) + field_error
        discrepancy = abs(ref - val)
        control = abs(ref - p @ raw[2, track.LIFT])
        assert discrepancy.max() < err and control.max() > err
        panels.append(
            {
                "home": panel["home"],
                "tags": order,
                "tests": ref.size,
                "max_error": float(discrepancy.max()),
                "allowance": float(err),
                "raw_max": float(control.max()),
                "raw_failures": int((control > err).sum()),
            }
        )
    return {
        "lag_tests": 135,
        "turned_max": float(abs(pred - z).max()),
        "allowance": field_error,
        "raw_max": float(abs(pred - raw).max()),
        "stops": panels,
    }


def make():
    files = [PILOT, track.SURFACE, track.COLOUR, track.beat.INPUT, paths.INPUT]
    pilot, surf, colour, beat, marks = [json.loads(f.read_bytes()) for f in files]
    check = opening.read()
    assert all(
        r["manifest_sha256"] == check["manifest_sha256"]
        for r in (pilot, surf, colour, beat, marks)
    )
    assert pilot["guide"] == surf["guide"] == opening.GUIDE
    assert pilot["opening_sha256"] == digest(opening.FILE)
    assert surf["colour_sha256"] == marks["colour_sha256"] == digest(track.COLOUR)
    assert beat["pair_sha256"] == digest(PILOT)
    assert colour["pair_clock_source_sha256"] == digest(track.beat.INPUT)
    assert surf["sightings"] == [list(p) for p in combinations(range(5), 2)]
    assert colour["positions"] == [list(p) for p in track.PAIRS]
    assert surf["width"] == 3 and surf["lags"] == [0, 2, 4]
    rows = {x: delay(surf["probes"]["raw"], surf["digits"], x) for x in ROWS}
    d, fit = infer(rows)
    r, eps, details = frame(d)
    control, span = audit(pilot, d, r, details)
    # Independent check of the raw component allowance by the directly
    # registered individual distances, without turning any aperture.
    raw = track.signal(surf["probes"]["raw"], surf["digits"])
    defects = []
    for row in ROWS:
        i, j = map(SITES.index, row.split())
        a, b = [span(*key) for key in legs(row)]
        s = (3 + 1j * np.asarray(surf["lags"])) ** 2
        defects.extend(abs(raw[:, i, j] - 9 / (np.sqrt(s + a) * np.sqrt(s + b))))
    if max(defects) > float(RADIUS):
        raise ValueError("Unturned quadrature")
    pulses = causal(pilot, marks, surf, colour, beat)
    assert pulses["label_blind_AE"][1] < d["AE"].lo
    for x in SITES:
        a, b = pulses["legs"][x]
        assert max(a, float(d[x].lo)) <= min(b, float(d[x].hi))
    return {
        **{k: pilot[k] for k in ("manifest_sha256", "run", "release", "guide")},
        "source_sha256": {f.name: digest(f) for f in files},
        "scope": "Calculated strict-release follow-up. Ten causal triggers on the registered apertures and nine disjoint raw ratios give separate ruler inversions. The regular planar response and the pulse apparatus are supplied.",
        "causal": pulses,
        "delays": {x: v.export() for x, v in rows.items()},
        "raw_component_radius": float(RADIUS),
        "raw_pilot_discrepancy": float(max(defects)),
        "legs": {x: v.export() for x, v in d.items()},
        "fit": fit,
        "square_error": eps,
        "controls": control,
        "circular": gates(span, details),
        "field": field(surf, r, eps, colour, beat),
        "sightings": details,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
