"""Portable verification of the exposed prism lines and selected raw observer records."""

import argparse
from copy import deepcopy
from dataclasses import dataclass
import json
from math import (
    acos,
    asin,
    atan2,
    cos,
    floor,
    hypot,
    inf,
    isfinite,
    log,
    nextafter,
    pi,
    sin,
    sqrt,
)
from pathlib import Path


HERE = Path(__file__).resolve().parent
INPUT = "counts_and_intervals.json"
SHOTS = 2**52
RULER_SHOTS = 2**30
ALPHA = 0.01
COMPARISONS = 2**26
SOURCE_ERROR = 2**-31
BENCH_ERROR = 2**-36
ROUNDING = 2e-13
HALF_TAG = 1e-5
OFF_LINE = ((2**26) * sin(HALF_TAG / 2)) ** -4 + 1e-20
COUNTS_BY_ARM = {
    "reference_1_45": (1, 45, 2),
    "native_1_45": (1, 45, 23),
    "native_2_180": (2, 180, 33),
    "changed_1_45": (1, 45, 31),
    "changed_2_180": (2, 180, 47),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


@dataclass(frozen=True)
class Band:
    lo: float
    hi: float

    def __post_init__(self):
        require(
            isfinite(self.lo) and isfinite(self.hi) and self.lo <= self.hi,
            "Invalid comparison interval",
        )

    @classmethod
    def rounded(cls, lo, hi):
        return cls(nextafter(lo, -inf), nextafter(hi, inf))

    @classmethod
    def read(cls, midpoint, width):
        return cls.rounded(midpoint - width - ROUNDING, midpoint + width + ROUNDING)

    def __add__(self, other):
        return self.rounded(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self.rounded(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        endpoints = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return self.rounded(min(endpoints), max(endpoints))

    def __truediv__(self, other):
        require(other.lo > 0, "Positive reference could not be resolved")
        return self * self.rounded(1 / other.hi, 1 / other.lo)

    def scaled(self, factor):
        return self * Band(factor, factor)

    def increasing(self, function):
        return self.rounded(function(self.lo), function(self.hi))

    def square(self):
        require(self.lo >= 0, "Positive comparison was not resolved")
        return self.increasing(lambda x: x * x)

    def overlaps(self, other):
        return self.lo <= other.hi and other.lo <= self.hi

    def inside(self, lo, hi):
        return lo <= self.lo <= self.hi <= hi


def half_sine_square(band):
    require(band.inside(0, pi), "Ordinary phase outside the principal interval")
    return band.increasing(lambda x: sin(x / 2) ** 2)


def confidence(shots):
    return sqrt(2 * log(2 * COMPARISONS / ALPHA) / shots)


def score(counts):
    require(
        len(counts) == 4 and all(type(x) is int and x >= 0 for x in counts),
        "Incomplete two-sign counts",
    )
    require(sum(counts) == SHOTS, "Changed original-start denominator")
    return (counts[0] - counts[1] - counts[2] + counts[3]) / SHOTS


def phase_pair(pair, reverse=False):
    x, y = map(score, pair)
    pad = confidence(SHOTS) + BENCH_ERROR
    require(hypot(x, y) > 2 * pad, "Isolated phase reference lost contrast")
    return Band.read(atan2(-y if reverse else y, x), asin(sqrt(2) * pad / hypot(x, y)))


def calibration(row):
    a = phase_pair(row["coupling"][:2], reverse=True)
    b = phase_pair(row["coupling"][2:])
    time = Band(0, 0)
    for i, count in enumerate((1, 4, 4, 8)):
        time += phase_pair(row["clock"][2 * i : 2 * i + 2], reverse=True).scaled(count)
    require(time.inside(6, 7), "The full physical cycle is unresolved")
    require(
        a.inside(0, pi / 2) and b.inside(0, pi / 2), "Invalid isolated contact angles"
    )

    supply = row["ruler_arrivals"]
    require(
        len(supply) == 2 * (2 * row["dimers"] - 1),
        "Incomplete contact-hop range record",
    )
    for on, off in zip(supply[::2], supply[1::2], strict=True):
        require(
            all(type(x) is int and 0 <= x <= RULER_SHOTS for x in (on, off)),
            "Invalid ruler count",
        )
        require(
            (on - off) / RULER_SHOTS > confidence(RULER_SHOTS),
            "Contact-hop ruler lost transfer",
        )
    reads = list(map(score, row["handoff"]))
    require(len(reads) == 8, "Incomplete near-neighbor comparison")
    margin = confidence(SHOTS) + BENCH_ERROR
    transport = max(map(abs, reads[:4])) - margin
    require(
        transport > 0.01 and max(map(abs, reads[4:])) <= margin,
        "Moving or shuttered control failed",
    )
    return a, b, time, transport


def temporal(counts, tag):
    require(len(counts) == 2 and 0 < tag < pi / 8, "Invalid clock-comparison tag")
    lag = floor(pi / (2 * tag))
    require(
        pi / 4 < lag * (tag - HALF_TAG) < lag * (tag + HALF_TAG) < 3 * pi / 4,
        "Temporal alias could not be resolved",
    )
    early, late = (
        Band.read(score(count), confidence(SHOTS) + SOURCE_ERROR) for count in counts
    )
    ratio = late / early
    off = 2 * OFF_LINE / early.lo
    phase = Band.rounded(
        acos(min(1, ratio.hi + off)) / lag, acos(max(-1, ratio.lo - off)) / lag
    )
    require(
        phase.overlaps(Band.read(tag, HALF_TAG)),
        "Held time disagrees with its independent tag",
    )
    return phase


def critical(row, bench):
    a, b, time, _ = bench
    difference = a - b
    require(
        difference.overlaps(Band(0, 0)), "Critical comparison has a nonzero phase gap"
    )
    leakage = sin(max(-difference.lo, difference.hi) / 2) ** 2
    require(
        [r[0] for r in row["lines"]] == [4, 5],
        "Critical calibration or held line missing",
    )
    weights = []
    for _, q_lo, q_hi, tag, counts in row["lines"]:
        phase = temporal(counts, tag)
        weights.append(
            (half_sine_square(phase) - Band(0, leakage))
            / half_sine_square(Band(q_lo, q_hi))
        )
    require(
        weights[0].overlaps(weights[1]),
        "Held critical line misses the calibrated speed",
    )
    return weights[0], weights[0].increasing(sqrt) / time


def material(bench, reference_bench, weight):
    a, b, time, _ = bench
    a0, b0, _, _ = reference_bench
    d = a - b
    require(d.lo > 0, "Massive phase gap is unresolved")
    difference = d.increasing(lambda x: x / sin(x))
    v = (
        weight
        * (a.increasing(sin) * b.increasing(sin))
        / (a0.increasing(sin) * b0.increasing(sin))
    )
    speed_squared = v * difference / time.square()
    return d, v, time, speed_squared


def forecast(q, scale, parameters):
    gap, v, time, speed_squared = parameters
    z = half_sine_square(gap) + v * half_sine_square(q)
    exact = z.increasing(lambda x: 2 * asin(sqrt(x))) / time
    m = (gap / time).scaled(scale)
    k = q.scaled(scale)
    tangent = m + speed_squared * k.square() / m.scaled(2)
    z0 = sin(gap.hi / 2) ** 2
    bound = (
        q.hi**4
        / time.lo**2
        * scale**2
        * (v.hi / (12 * (1 - z0)) + v.hi**2 / (8 * (1 - z.hi) ** 2))
    )
    return exact.scaled(scale), tangent, nextafter(bound, inf)


def finite_drift(scale, time0):
    a, mu, unlike_cost, exchange = 1 / 8, 1 / 16, 65 / 2, 1 / 2
    gap = mu / scale
    rho = (exchange * a / (4 * unlike_cost)) ** 2
    elapsed = (gap / unlike_cost) * rho / (1 - rho)
    mass = 2 * mu**2 * elapsed / time0**3
    speed = (
        sin(a) * gap + sin(a) ** 2 * gap**2 / (6 - gap**2)
    ) / time0**2 + 2 * sin(a) ** 2 * elapsed / time0**3
    return mass, speed


def in_window(k, bounds):
    return k.inside(*bounds)


def gate_lines(key, row, own, native, speed, ref_gap, ref_time):
    low = outer = 0
    for rank, lo, hi, omega_lo, omega_hi in row["lines"]:
        k = Band(lo, hi)
        omega = Band(omega_lo, omega_hi)
        scale = row["scale"]
        q = k.scaled(1 / scale)
        expected, tangent, remainder = forecast(q, scale, own)
        require(
            omega.overlaps(expected), f"{key} rank {rank} misses its finite prediction"
        )
        is_low = in_window(k, (0.15, 0.50))
        is_outer = in_window(k, (0.75, 0.95))
        low += is_low
        outer += is_outer
        if key.startswith("changed") and (is_low or is_outer):
            comparator = forecast(q, scale, native)[0]
            require(
                not omega.overlaps(comparator),
                f"{key} rank {rank} passes the native-law forecast",
            )
        if key.startswith("native") and (is_low or is_outer):
            common = ref_gap.square() + speed.square() * k.square()
            residual = omega.square() - common
            require(
                not residual.overlaps(Band(0, 0)),
                f"{key} rank {rank} passes the uncorrected common shell",
            )
            if is_low:
                drift_m, drift_c = finite_drift(scale, ref_time.lo)
                allowance = drift_m + drift_c * k.hi**2 + remainder
                require(
                    residual.overlaps(Band.read(0, allowance)),
                    f"{key} rank {rank} misses its finite common-speed bound",
                )
                require(
                    not omega.overlaps(tangent),
                    f"{key} rank {rank} passes its parabolic tangent",
                )
    count = (5, 3) if row["scale"] == 1 else (10, 6)
    require((low, outer) == count, f"{key} changed the enrolled low or outer intervals")
    return {"low": low, "outer": outer}


def raw_spatial(records, dimers, stride, parity):
    require(len(records) == 12, "Raw spatial subset has missing rows")
    products = []
    coords = []
    for i, column, *counts in records:
        require(
            i % 2 == parity and 8 <= i < dimers - 8,
            "Raw spatial addresses do not match their bank",
        )
        require(
            column in (4, 11) and len(counts) == 5,
            "Raw spatial quadratures are incomplete",
        )
        coords.append((i, column))
        origin = (column // 2 + 1) * dimers // 9
        x, minus1, plus1, minus8, plus8 = [
            score(reads) * (-1 if (i + offset + origin) % 2 else 1)
            for offset, reads in zip((0, -1, 1, -8, 8), counts, strict=True)
        ]
        y = (minus1 + plus1) / 2 if stride == 1 else (minus8 + plus8) / 2
        products.append((x, y))
    require(
        coords == [(i, c) for i in range(8 + parity, dimers - 8, 28) for c in (4, 11)],
        "Raw spatial sample selection differs",
    )
    norm = sum(x * x for x, _ in products)
    require(norm > 0, "Raw spatial sample has no contrast")
    ratio = sum(x * y for x, y in products) / norm
    spread = (
        2
        * (confidence(SHOTS) + SOURCE_ERROR + OFF_LINE)
        * sum(abs(x) for x, _ in products)
        / norm
    )
    span = Band.read(ratio, spread)
    require(span.lo < 1 and -1 < span.hi, "Raw spatial fringe has no phase")
    return Band.rounded(acos(min(1, span.hi)) / stride, acos(max(-1, span.lo)) / stride)


def selected_raw(example, row, local):
    require(
        example["arm"] == "native_2_180",
        "The raw example must be on the exposed longer native guide",
    )
    low_ranks = [r[0] for r in row["lines"] if Band(*r[1:3]).inside(0.15, 0.50)]
    require(
        example["rank"] == low_ranks[len(low_ranks) // 2],
        "The fixed raw example rank changed",
    )
    scale = row["scale"]
    k = []
    for p, name in enumerate(("even", "odd")):
        coarse = raw_spatial(example[name], row["dimers"], 1, p)
        fine = raw_spatial(example[name], row["dimers"], 8, p)
        require(
            coarse.hi < pi / 8 and coarse.overlaps(fine),
            "A raw spatial alias could not be resolved",
        )
        k.append(fine.scaled(scale))
    require(k[0].overlaps(k[1]), "Independent raw spatial banks disagree")
    raw_k = Band(max(s.lo for s in k), min(s.hi for s in k))
    sampled_omega = (temporal(example["time"], example["scout_tag"]) / local[2]).scaled(
        scale
    )
    reduced = next(r for r in row["lines"] if r[0] == example["rank"])
    require(
        raw_k.overlaps(Band(*reduced[1:3]))
        and sampled_omega.overlaps(Band(*reduced[3:])),
        "Selected raw time and space disagree with the reduced line",
    )
    return {
        "rank": example["rank"],
        "macro_k": [raw_k.lo, raw_k.hi],
        "macro_frequency": [sampled_omega.lo, sampled_omega.hi],
    }


def reduce(data):
    records = data["arms"]
    require(set(records) == set(COUNTS_BY_ARM), "Exposed arm inventory changed")
    calibration_by_arm = {}
    for key, (scale, n, number) in COUNTS_BY_ARM.items():
        row = records[key]
        require(
            (row["scale"], row["dimers"], len(row["lines"])) == (scale, n, number),
            "Exposed line inventory changed",
        )
        ranks = [r[0] for r in row["lines"]]
        require(
            all(type(x) is int and x > 0 for x in ranks)
            and sorted(set(ranks)) == ranks,
            "Line ranks are invalid or repeated",
        )
        calibration_by_arm[key] = calibration(row)
    key = "reference_1_45"
    reference = calibration_by_arm[key]
    v0, speed = critical(records[key], reference)
    ref_time = reference[2]
    material_by_arm = {
        k: material(v, reference, v0) for k, v in calibration_by_arm.items() if k != key
    }
    scaled_gaps = [
        material_by_arm[name][0].scaled(scale)
        for scale, name in ((1, "native_1_45"), (2, "native_2_180"))
    ]
    shared = Band(max(v.lo for v in scaled_gaps), min(v.hi for v in scaled_gaps))
    require(
        shared.overlaps(Band(1 / 16, 1 / 16)),
        "Native macro gaps no longer give the independent reference",
    )
    ref_gap = shared / ref_time
    outcomes = {}
    for arm, model in material_by_arm.items():
        native = material_by_arm["native" + arm[arm.find("_") :]]
        outcomes[arm] = gate_lines(
            arm, records[arm], model, native, speed, ref_gap, ref_time
        )
        if arm.startswith("changed"):
            scale = records[arm]["scale"]
            observed = (model[0] / model[2]).scaled(scale)
            control = (native[0] / native[2]).scaled(scale)
            require(
                not observed.overlaps(control),
                "The changed contact retains the native macro gap",
            )
    sample = selected_raw(
        data["raw_example"], records["native_2_180"], calibration_by_arm["native_2_180"]
    )
    raw_k = Band(*sample["macro_k"])
    raw_omega = Band(*sample["macro_frequency"])
    expected, tangent, remainder = forecast(
        raw_k.scaled(0.5), 2, material_by_arm["native_2_180"]
    )
    require(
        raw_omega.overlaps(expected) and not raw_omega.overlaps(tangent),
        "Raw independent line misses its finite prediction or passes the tangent",
    )
    drift_m, drift_c = finite_drift(2, ref_time.lo)
    residual = raw_omega.square() - (ref_gap.square() + speed.square() * raw_k.square())
    require(
        residual.overlaps(Band.read(0, drift_m + drift_c * raw_k.hi**2 + remainder)),
        "Raw independent line misses the finite common-speed bound",
    )
    return {
        "outcomes": outcomes,
        "raw_example": sample,
        "reference_speed": [speed.lo, speed.hi],
        "reference_macro_gap": [ref_gap.lo, ref_gap.hi],
    }


def check(directory):
    """Check the compact inputs in this module's directory and return its reductions."""
    data = json.loads((Path(directory) / INPUT).read_bytes())
    result = reduce(data)
    print(
        "Development prism: 15 native low lines pass the finite shell and reject the tangent; "
        "9 outer native lines reject the uncorrected shell; 15 low and 9 outer mobile changes miss the native law. "
        "Selected raw time and spatial banks agree."
    )
    return result


def negative(directory):
    archived = json.loads((Path(directory) / INPUT).read_bytes())
    reduce(archived)

    changed = deepcopy(archived)
    line = next(
        r
        for r in changed["arms"]["native_1_45"]["lines"]
        if Band(*r[1:3]).inside(0.15, 0.50)
    )
    line[-2:] = [x + 0.003 for x in line[-2:]]
    try:
        reduce(changed)
    except ValueError as exc:
        require(
            "misses its finite prediction" in str(exc),
            "Altered frequency failed for the wrong reason",
        )
    else:
        raise ValueError("An altered low interval passed the scientific gate")

    changed = deepcopy(archived)
    raw = changed["raw_example"]
    first = score(raw["time"][0])
    lag = floor(pi / (2 * raw["scout_tag"]))
    theta = acos(score(raw["time"][1]) / first) / lag + 7e-6
    good = round(SHOTS * (1 + first * cos(lag * theta)) / 2)
    bad = SHOTS - good
    raw["time"][1] = [good // 2, bad // 2, bad - bad // 2, good - good // 2]
    try:
        reduce(changed)
    except ValueError as exc:
        require(
            "Selected raw time and space disagree" in str(exc),
            "Altered raw clock failed for the wrong reason",
        )
    else:
        raise ValueError("A changed raw time record passed the selected-line check")
    print(
        "Both valid-shape negative records were rejected by their scientific comparisons."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", action="store_true")
    args = parser.parse_args()
    negative(HERE) if args.negative else check(HERE)
