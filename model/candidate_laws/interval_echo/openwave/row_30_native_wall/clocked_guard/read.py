"""Reduce clock, ruler, orientation and held sign banks to observer comparisons."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from math import acos, asin, atan2, cos, hypot, log, pi, sin, sqrt

import numpy as np

from . import acquire as source

HERE = source.HERE
RAW = HERE / "counts.npz"
RECEIPT = HERE / "receipt.json"
PROTOCOL = HERE / "PROTOCOL.md"
ALPHA = 0.01
FAMILY_LIMIT = 40000
ROUNDING = 2e-13
CALENDAR_MULTIPLICITIES = (1, 4, 4, 8)


@dataclass(frozen=True)
class Span:
    lo: float
    hi: float

    @classmethod
    def about(cls, center, width):
        return cls(float(center - width - ROUNDING), float(center + width + ROUNDING))

    def __add__(self, item):
        return Span(self.lo + item.lo, self.hi + item.hi)

    def __sub__(self, item):
        return Span(self.lo - item.hi, self.hi - item.lo)

    def __mul__(self, item):
        corners = [a * b for a in self.bounds() for b in item.bounds()]
        return Span(min(corners), max(corners))

    def __truediv__(self, item):
        assert item.lo > 0
        return self * Span(1 / item.hi, 1 / item.lo)

    def bounds(self):
        return [self.lo, self.hi]

    def sine(self):
        assert 0 <= self.lo <= self.hi < pi / 2
        return Span(sin(self.lo), sin(self.hi))

    def half(self):
        return Span(self.lo / 2, self.hi / 2)

    def square(self):
        assert self.lo >= 0
        return Span(self.lo**2, self.hi**2)

    def root(self):
        assert self.lo >= 0
        return Span(sqrt(self.lo), sqrt(self.hi))

    def scale(self, factor):
        assert factor >= 0
        return Span(factor * self.lo, factor * self.hi)

    def intersects(self, item):
        return self.lo <= item.hi and item.lo <= self.hi


def confidence(shots):
    # Range-two Hoeffding interval for signed products, simultaneous by union bound.
    return sqrt(2 * log(2 * FAMILY_LIMIT / ALPHA) / shots)


def phase(center, width=confidence(source.REPEATS)):
    x, y = center
    radius = asin(sqrt(2) * width / hypot(x, y))
    return Span.about(atan2(y, x), radius)


def clock_and_couplings(bank, panel):
    couplings = source.product_mean(bank[f"{panel.key}_coupling"])
    clock = source.product_mean(bank[f"{panel.key}_clock"])
    phases = [phase((x, -y)) for x, y in clock]
    time = Span(0, 0)
    for count, interval in zip(CALENDAR_MULTIPLICITIES, phases, strict=True):
        time = time + interval.scale(count)
    a = phase((couplings[0], -couplings[1]))
    b = phase(couplings[2:])
    return time, a, b, phases


def ruler(bank):
    routes, degrees = source.verify.certify_route()
    assert bank.shape == (len(routes) - 1, 2, 2)
    paths = []
    error = confidence(source.RULER_SHOTS) / 2
    for i, row in enumerate(bank):
        np.testing.assert_array_equal(row.sum(axis=-1), source.RULER_SHOTS)
        arrival = row[:, 1] / source.RULER_SHOTS
        assert arrival[0] - error > arrival[1] + error
        paths.append(
            {
                "addresses": [routes[i], routes[i + 1]],
                "degree": list(degrees[i : i + 2]),
                "open_arrival": float(arrival[0]),
                "shuttered_arrival": float(arrival[1]),
            }
        )
    return paths


def phase_read(counts, tag):
    assert 0 < source.LAG * (tag - source.ISOLATION / 2)
    assert source.LAG * (tag + source.ISOLATION / 2) < pi
    spread = confidence(source.REPEATS) + source.FILTER_ERROR
    first, later = [Span.about(x, spread) for x in source.product_mean(counts)]
    quotient = later / first
    haze = 2 * source.OFF_TARGET / first.lo
    outcome = Span(
        acos(min(1, quotient.hi + haze)) / source.LAG,
        acos(max(-1, quotient.lo - haze)) / source.LAG,
    )
    assert outcome.lo > tag - source.ISOLATION / 2
    assert outcome.hi < tag + source.ISOLATION / 2
    return outcome


def spatial_stencil(counts, n, parity):
    # The sender and receiver compare signs in the same staggered convention.
    rows = np.arange(n)
    gauge = (1.0 - 2 * (rows % 2))[:, None, None]
    frame = source.product_mean(counts).reshape(n, 2, -1) * gauge
    frame *= gauge[:, 0, 0][source.sender_columns(n) // 2]
    sites = rows[1:-1][rows[1:-1] % 2 == parity]
    x = frame[sites]
    y = (frame[sites - 1] + frame[sites + 1]) / 2
    norm = np.sum(x**2)
    assert norm > 1e-4
    correlation = np.sum(x * y) / norm
    # Each additive coordinate has the stated error. Off-line spectral terms have
    # operator norm at most OFF_TARGET, so bound every entry without measuring a state.
    total_error = confidence(source.REPEATS) + source.FILTER_ERROR + source.OFF_TARGET
    spread = 2 * total_error * np.sum(abs(x)) / norm
    result = Span.about(correlation, spread)
    assert -1 < result.lo < result.hi < 1
    return Span(acos(result.hi), acos(result.lo))


def within_window(record, gap, velocity_squared, time, weight):
    k, omega = record["k"], record["omega"]
    m = gap / time
    exact_sine_squared = gap.half().sine().square() + weight * k.half().sine().square()
    exact = (
        Span(
            2 * asin(sqrt(exact_sine_squared.lo)), 2 * asin(sqrt(exact_sine_squared.hi))
        )
        / time
    )
    continuum = (m.square() + velocity_squared * k.square()).root()
    tangent = m + (velocity_squared * k.square()) / m.scale(2)
    z0 = sin(gap.hi / 2) ** 2
    z_max = z0 + weight.hi * sin(k.hi / 2) ** 2
    squared_bound = (
        k.hi**4
        / time.lo**2
        * (weight.hi / (12 * (1 - z0)) + weight.hi**2 / (8 * (1 - z_max) ** 2))
    )
    squared_residue = omega.square() - continuum.square()
    envelope = Span(-squared_bound, squared_bound)
    return {
        "exact_native_frequency": exact.bounds(),
        "ordinary_continuum_frequency": continuum.bounds(),
        "parabolic_frequency_tangent": tangent.bounds(),
        "squared_frequency_residual": squared_residue.bounds(),
        "finite_fourth_order_bound": squared_bound,
        "exact_native_test": omega.intersects(exact),
        "ordinary_continuum_exact_test": omega.intersects(continuum),
        "ordinary_envelope_test": squared_residue.intersects(envelope),
        "entire_residual_in_envelope": envelope.lo <= squared_residue.lo
        and squared_residue.hi <= envelope.hi,
        "parabolic_tangent_test": omega.intersects(tangent),
    }


def read_panel(bank, panel):
    key = panel.key
    for name, shape, trials in (
        ("scout", (source.SCOUT_STEPS, 4), source.SCOUT_SHOTS),
        ("time", (len(panel.ranks), 2, 4), source.REPEATS),
        ("space", (len(panel.ranks), 2 * panel.dimers, 6, 4), source.REPEATS),
        ("space_check", (len(panel.ranks), 2 * panel.dimers, 6, 4), source.REPEATS),
        ("coupling", (4, 4), source.REPEATS),
        ("clock", (4, 2, 4), source.REPEATS),
        ("handoff", (2, 2, 2, 4), source.REPEATS),
    ):
        values = bank[f"{key}_{name}"]
        assert values.shape == shape and values.min() >= 0
        np.testing.assert_array_equal(values.sum(axis=-1), trials)

    t, a, b, clock_segments = clock_and_couplings(bank, panel)
    assert (
        t.lo > 6.8 and t.hi < 6.81
    )  # Includes time spent in all swap and shuttered waits.
    assert a.lo > 0 and b.lo > 0
    motion = source.product_mean(bank[f"{key}_handoff"])
    assert np.max(abs(motion[0])) - confidence(source.REPEATS) > 0.01
    assert np.max(abs(motion[1])) < confidence(source.REPEATS)
    tags = source.scout(bank[f"{key}_scout"], panel.dimers)
    lines = {}
    for i, rank in enumerate(panel.ranks):
        tag = tags[rank - 1]
        theta = phase_read(bank[f"{key}_time"][i], tag)
        q = spatial_stencil(bank[f"{key}_space"][i], panel.dimers, 0)
        stencil_check = spatial_stencil(bank[f"{key}_space_check"][i], panel.dimers, 1)
        assert q.intersects(stencil_check)
        lines[rank] = {
            "theta": theta,
            "k": q,
            "omega": theta / t,
            "stencil_check": stencil_check,
        }
    return {
        "lines": lines,
        "time": t,
        "angles": (a, b),
        "segments": clock_segments,
        "handoff": motion.tolist(),
    }


def speed_weight(record, full_angles):
    delta = full_angles[0] - full_angles[1]
    assert delta.lo <= 0 <= delta.hi
    rest_phase_max = max(-delta.lo, delta.hi)
    numerator = record["theta"].half().sine().square() - Span(
        0, sin(rest_phase_max / 2) ** 2
    )
    return numerator / record["k"].half().sine().square()


def response(bank):
    held_draw_count = sum(
        values.size // values.shape[-1]
        for name, values in bank.items()
        if not name.endswith("_scout")
    )
    assert held_draw_count < FAMILY_LIMIT
    rows = {p.key: read_panel(bank, p) for p in source.panels()}
    massless = rows["full_45"]
    massive = rows["mass_45"]
    changed = rows["reduced_unlike_45"]
    a0, b0 = massless["angles"]
    a, b = massive["angles"]
    ac, bc = changed["angles"]
    assert all(a.intersects(panel["angles"][0]) for panel in rows.values())
    assert b.intersects(rows["mass_23"]["angles"][1])
    assert a0.intersects(rows["full_23"]["angles"][1])
    assert bc.hi < b.lo
    assert massive["time"].intersects(changed["time"])
    assert massless["time"].intersects(rows["full_23"]["time"])
    assert massive["time"].intersects(rows["mass_23"]["time"])
    v0 = speed_weight(massless["lines"][4], (a0, b0))
    assert v0.intersects(a0.sine() * b0.sine())
    from_full_counts = v0 / massless["time"].square()
    gap = a - b
    native_weight = v0 * (a.sine() * b.sine()) / (a0.sine() * b0.sine())
    native_mass = gap / massive["time"]
    # D/sin(D) is increasing on the positive branch. Use a paired enclosure.
    gap_factor = Span(gap.lo / sin(gap.lo), gap.hi / sin(gap.hi))
    velocity_sq = (native_weight / massive["time"].square()) * gap_factor
    common_speed_weight = (from_full_counts * massive["time"].square()) / gap_factor
    changed_gap = ac - bc
    changed_weight = v0 * (ac.sine() * bc.sine()) / (a0.sine() * b0.sine())
    changed_velocity_sq = (changed_weight / changed["time"].square()) * Span(
        changed_gap.lo / sin(changed_gap.lo), changed_gap.hi / sin(changed_gap.hi)
    )
    records = {}
    confirmations = {
        "below_half": 0,
        "rejected_tangent_below_half": 0,
        "rejected_exact_continuum_above_half": 0,
        "mobile_changed_law_rejections": 0,
        "rejected_unchanged_full_speed_below_half_with_envelope": 0,
    }
    for panel in source.panels():
        row = rows[panel.key]
        entries = []
        for rank, observations in row["lines"].items():
            result = {}
            if panel.arm == source.FULL:
                result["speed_weight_from_line"] = speed_weight(
                    observations, row["angles"]
                ).bounds()
                assert v0.intersects(Span(*result["speed_weight_from_line"]))
            else:
                native = within_window(
                    observations, gap, velocity_sq, massive["time"], native_weight
                )
                result["native_prediction"] = native
                if panel.arm == source.MASS:
                    assert (
                        native["exact_native_test"] and native["ordinary_envelope_test"]
                    )
                    if observations["k"].hi <= source.K_LIMIT:
                        confirmations["below_half"] += 1
                        confirmations["rejected_tangent_below_half"] += int(
                            not native["parabolic_tangent_test"]
                        )
                        full_speed = within_window(
                            observations,
                            gap,
                            from_full_counts,
                            massive["time"],
                            common_speed_weight,
                        )
                        result["unchanged_full_speed_prediction"] = full_speed
                        confirmations[
                            "rejected_unchanged_full_speed_below_half_with_envelope"
                        ] += int(not full_speed["ordinary_envelope_test"])
                    else:
                        confirmations["rejected_exact_continuum_above_half"] += int(
                            not native["ordinary_continuum_exact_test"]
                        )
                else:
                    controlled = within_window(
                        observations,
                        changed_gap,
                        changed_velocity_sq,
                        changed["time"],
                        changed_weight,
                    )
                    assert (
                        controlled["exact_native_test"]
                        and controlled["ordinary_envelope_test"]
                    )
                    assert (
                        not native["exact_native_test"]
                        and not native["ordinary_envelope_test"]
                    )
                    confirmations["mobile_changed_law_rejections"] += 1
                    result["changed_prediction"] = controlled
            entries.append(
                {
                    "rank_in_preparation_scout": rank,
                    **{
                        name: interval.bounds()
                        for name, interval in observations.items()
                    },
                    **result,
                }
            )
        records[panel.key] = {
            "dimers": panel.dimers,
            "link_duty": panel.duty,
            "native_unlike_coefficient": panel.unlike,
            "clock": row["time"].bounds(),
            "clock_segments": [segment.bounds() for segment in row["segments"]],
            "angles_from_separate_benches": [angle.bounds() for angle in row["angles"]],
            "adjacent_handoff_open_and_held": row["handoff"],
            "lines": entries,
        }

    assert confirmations["below_half"] == 10
    assert confirmations["rejected_tangent_below_half"] > 0
    assert confirmations["rejected_exact_continuum_above_half"] > 0
    assert confirmations["mobile_changed_law_rejections"] == 7
    assert confirmations["rejected_unchanged_full_speed_below_half_with_envelope"] == 10
    return {
        "scope": "Calculated native finite-count development records on an exposed guarded stock.",
        "outcomes": [[1, 1], [1, -1], [-1, 1], [-1, -1]],
        "native_timing_segments": [
            "intra",
            "link_quarter",
            "shutter_wait",
            "swap_quarter",
        ],
        "multiplicities": CALENDAR_MULTIPLICITIES,
        "observer_units": {
            "ordinary_k": "radians per two witnessed contact hops",
            "frequency": "radians per unit of the isolated native exchange clock",
            "measured_full_duty_reference_speed": from_full_counts.root().bounds(),
            "full_duty_squared_lattice_coefficient": v0.bounds(),
            "massive_rest_phase_gap_frequency": native_mass.bounds(),
            "massive_predicted_reference_speed": velocity_sq.root().bounds(),
            "reference_line": ["full_45", 4],
        },
        "confidence": {
            "family_error": ALPHA,
            "family_limit": FAMILY_LIMIT,
            "counted_comparisons": held_draw_count,
            "numeric_filter_allowance": source.FILTER_ERROR,
            "off_line_filter_weight_bound": source.OFF_TARGET,
            "phase_selector_isolation": source.ISOLATION,
            "phase_selector_timer_size": source.TIMER_SIZE,
            "lag_in_calendar_periods": source.LAG,
        },
        "acquisition": {
            "scout_appointments": source.SCOUT_STEPS,
            "trials_per_scout_appointment": source.SCOUT_SHOTS,
            "trials_per_ruler_record": source.RULER_SHOTS,
            "trials_per_held_record": source.REPEATS,
            "prng_seed_base": source.SEED,
            "massive_ordinary_k_window": [0, source.K_LIMIT],
        },
        "ruler_contacts": ruler(bank["ruler"]),
        "held_lines": confirmations,
        "panels": records,
    }


def render():
    with np.load(RAW, allow_pickle=False) as bank:
        result = response(bank)
    result["protocol_sha256"] = sha256(PROTOCOL.read_bytes()).hexdigest()
    result["count_bank_sha256"] = sha256(RAW.read_bytes()).hexdigest()
    return json.dumps(result, indent=2, allow_nan=False) + "\n"


def audit_scientific_gate():
    # Change one held clock record inside the same scout tag, leaving its
    # position, isolated coefficients and clock alone.
    with np.load(RAW, allow_pickle=False) as bank:
        checked = response(bank)
        mutation = dict(bank)
    rank = 7
    line = checked["panels"]["mass_45"]["lines"][rank - 1]
    shifted = sum(line["theta"]) / 2 + 0.00012
    counts = mutation["mass_45_time"]
    reference = source.product_mean(counts[rank - 1, 0])
    changed = cos(source.LAG * shifted) * reference
    concordant = round(source.REPEATS * (1 + changed) / 2)
    discordant = source.REPEATS - concordant
    counts[rank - 1, 1] = (
        concordant // 2,
        discordant // 2,
        discordant - discordant // 2,
        concordant - concordant // 2,
    )
    read_panel(mutation, source.panels()[3])
    try:
        response(mutation)
    except AssertionError:
        return
    raise AssertionError(
        "Accepted a changed held frequency with the original orbit and calibration."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--write",
        action="store_true",
        help="Acquire and save a new development bank and receipt",
    )
    modes.add_argument(
        "--check",
        action="store_true",
        help="Replay the frozen bank without running the generator",
    )
    modes.add_argument(
        "--audit-source",
        action="store_true",
        help="Repeat all native gates and acquisition checks",
    )
    modes.add_argument(
        "--audit-gate",
        action="store_true",
        help="Check that a plausible changed sign law fails",
    )
    arguments = parser.parse_args()
    if arguments.write:
        assert not RAW.exists() and not RECEIPT.exists()
        acquired = source.acquire()
        with RAW.open("xb") as sink:
            np.savez_compressed(sink, **acquired)
        with RECEIPT.open("x") as sink:
            sink.write(render())
    elif arguments.audit_source:
        acquired = source.acquire()
        with np.load(RAW, allow_pickle=False) as bank:
            for name in acquired:
                np.testing.assert_array_equal(bank[name], acquired[name])
    elif arguments.audit_gate:
        audit_scientific_gate()
    else:
        source.verify.compare(json.loads(RECEIPT.read_text()), json.loads(render()))
    summary = json.loads(RECEIPT.read_text())["held_lines"]
    print(summary)


if __name__ == "__main__":
    main()
