"""Cross-mode mass-shell and band-curvature tests on authenticated collider pointers."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches

HERE = Path(__file__).parent
NPHASE = 65536
NCURRENT = 32768
PANELS = {"exchange": None, "dirac-zero": 0.0, "dirac-light": 0.45, "dirac-heavy": 1.3}
FIXTURES = {"l13": (1719147, 161780), "l202": (4293383343, 4290841757, 4391485517, 4290827250)}
LENGTHS = (18, 24, 30)
SETTINGS = sum(len(sites) for sites in FIXTURES.values()) * len(PANELS) * sum(n - 2 for n in LENGTHS)
# Seven bounded sums per setting. The union bound also covers comparisons selected from these records.
LOG_TAIL = math.log(2 * 7 * SETTINGS / 0.01)
PHASE_RADIUS = math.sqrt(2 * LOG_TAIL / NPHASE)
Interval = tuple[float, float]


@dataclass(frozen=True)
class Reading:
    board: str
    fixture: int
    n: int
    panel: str
    mode: int
    energy: Interval
    speed: Interval  # signed along the orientation of measured momentum
    clock_hits: tuple[int, ...] = ()

    @property
    def p(self) -> float:
        return math.tau * abs(self.mode) / self.n


def quadrature(pair: list[int]) -> tuple[float, float]:
    if len(pair) != 2 or any(type(x) is not int or not 0 <= x <= NPHASE for x in pair):
        raise ValueError("Invalid pointer counts")
    return tuple(2 * x / NPHASE - 1 for x in pair)


def clock_phase(pair: list[int]) -> Interval:
    x, y = quadrature(pair)
    radius = math.hypot(x, y)
    error = math.sqrt(2) * PHASE_RADIUS
    if radius <= error:
        raise ValueError("Clock phase unresolved")
    angle, width = -math.atan2(y, x), math.asin(error / radius)
    return angle - width, angle + width


def intersect(a: Interval, b: Interval) -> Interval:
    return max(a[0], b[0]), min(a[1], b[1])


def energy_interval(first: list[int], last: list[int]) -> Interval:
    # The apparatus admits the principal early phase (|K| < 4 pi), away from its cut.
    early = clock_phase(first)
    if not -math.pi < early[0] <= early[1] < math.pi:
        raise ValueError("Short exposure crosses its phase cut")
    early_energy = 4 * early[0], 4 * early[1]
    late = clock_phase(last)
    low = math.ceil((4 * early_energy[0] - late[1]) / math.tau)
    high = math.floor((4 * early_energy[1] - late[0]) / math.tau)
    if low != high:
        raise ValueError("Long exposure has no unique winding")
    return intersect(early_energy, ((late[0] + low * math.tau) / 4, (late[1] + low * math.tau) / 4))


def read(row: list) -> Reading:
    board, fixture, n, panel, booking, *hits = row
    if len(hits) != 7:
        raise ValueError("Expected three quadrature pairs and one signed current")
    x, y = quadrature(hits[:2])
    modes = [m for m in range(1 - n // 2, n // 2 + 1)
             if abs(math.cos(math.tau * m / n) - x) <= PHASE_RADIUS
             and abs(-math.sin(math.tau * m / n) - y) <= PHASE_RADIUS]
    if modes != [booking] or not 0 < abs(booking) < n // 2:
        raise ValueError("Translation meter failed to identify the booked mode")
    energy = energy_interval(hits[2:4], hits[4:6])
    if not 0 < energy[0] <= energy[1]:
        raise ValueError("Unresolved kinetic frequency")
    net = hits[-1]
    exchange = panel == "exchange"
    banks = n if exchange else 1
    if type(net) is not int or abs(net) > banks * NCURRENT or (not exchange and net % 2):
        raise ValueError("Invalid current sum")
    gain = 0.5 if exchange else 0.8
    value = gain * net / NCURRENT * (1 if booking > 0 else -1)
    width = gain * math.sqrt(2 * banks * LOG_TAIL / NCURRENT)
    return Reading(board, fixture, n, panel, booking, energy, (value - width, value + width),
                   tuple(hits[2:6]))


def load() -> list[Reading]:
    rows = (HERE / "counters.jsonl").read_text(encoding="utf-8")
    if sha256(rows.encode()).hexdigest() != COUNTER_DIGEST:
        raise ValueError("Collider counter digest mismatch")
    data = [read(json.loads(line)) for line in rows.splitlines()]
    domain = {(board, fixture, n, panel, m) for board, sites in FIXTURES.items() for fixture in sites
              for n in LENGTHS for panel in PANELS for m in range(1 - n // 2, n // 2) if m}
    if len(data) != SETTINGS or {(r.board, r.fixture, r.n, r.panel, r.mode) for r in data} != domain:
        raise ValueError("Incomplete setting menu")
    return data


def bandwidth(records: list[Reading], *, parabolic: bool = False, use_current: bool = True) -> Interval:
    """Intersect the amplitude intervals of all clock and optional current readings."""
    interval = (0.0, math.inf)
    for r in records:
        p = r.p
        energy_factor = p*p/2 if parabolic else 2 * math.sin(p/2)**2
        interval = intersect(interval, (r.energy[0] / energy_factor, r.energy[1] / energy_factor))
        if use_current:
            speed_factor = p if parabolic else math.sin(p)
            interval = intersect(interval, (r.speed[0] / speed_factor, r.speed[1] / speed_factor))
    return interval


def shell_rest(records: list[Reading]) -> Interval:
    """Project the common energy-only mass shell onto nonnegative rest energy.

    Every allowed kinetic energy gives a strip between two affine functions
    of R for c^2. The largest lower line must lie below every upper line.
    """
    lines = []
    for r in records:
        p2 = r.p**2
        lines.append([(e*e/p2, 2*e/p2) for e in r.energy])
    lower, upper = 0.0, math.inf
    for (a, b), _ in lines:
        for _, (u, v) in lines:
            if b > v:
                upper = min(upper, (u-a)/(b-v))
            elif b < v:
                lower = max(lower, (u-a)/(b-v))
            elif a > u:
                return math.inf, -math.inf
    return lower, upper


def accepted(bounds: Interval) -> bool:
    return bounds[0] <= bounds[1]


def first_failure(records: list[Reading], check) -> dict | None:
    by_mode: dict[Fraction, list] = {}
    for r in records:
        by_mode.setdefault(Fraction(abs(r.mode), r.n), []).append(r)
    band: list[Reading] = []
    last = None
    for mode, group in sorted(by_mode.items()):
        band.extend(group)
        if not accepted(check(band)):
            witness = list(band)
            for record in band:
                smaller = [r for r in witness if r != record]
                if not accepted(check(smaller)):
                    witness = smaller
            return {"last_compatible_abs_mode_over_length": last,
                    "first_incompatible_abs_mode_over_length": str(mode), "settings_in_band": len(band),
                    "witnesses_individually_pass_ratio_test": all(
                        accepted(intersect((1., 2.), (r.p*r.speed[0]/r.energy[1], r.p*r.speed[1]/r.energy[0])))
                        for r in witness),
                    "incompatible_subset_fixture_length_mode": [[r.fixture, r.n, r.mode] for r in witness]}
        last = str(mode)
    return None


def rounded(bounds: Interval) -> list:
    return [round(x, 9) if math.isfinite(x) else None for x in bounds]


def clock_residual(r: Reading, frequency: float) -> float:
    """Largest discrepancy against the four signed means, before phase unwrapping."""
    predicted = [v for time in (0.25, 4.) for v in
                 (math.cos(time * frequency), -math.sin(time * frequency))]
    return max(abs(2 * hit / NPHASE - 1 - v) for hit, v in zip(r.clock_hits, predicted, strict=True))


def clock_aliases(exchange: list[Reading]) -> dict:
    # This alternative was chosen against the three witness momenta. Its
    # raw-clock and independent current comparisons retain both boards and signs.
    c, rest = 1921.046707, 25.887672
    modes = (Fraction(2, 15), Fraction(1, 4), Fraction(7, 24))
    witness = []
    for mode in modes:
        rows = [r for r in exchange if Fraction(abs(r.mode), r.n) == mode]
        p = math.tau * float(mode)
        total = math.hypot(rest, c*p)
        kinetic, v = total - rest, c*c*p / total
        period = 4 * math.tau
        winding = round(kinetic / period)
        worst = max(clock_residual(r, kinetic) for r in rows)
        witness.append({
            "abs_mode_over_length": str(mode), "settings": len(rows),
            "short_winding": winding, "frequency": round(kinetic, 9),
            "principal_representative": round(kinetic - period*winding, 9),
            "maximum_quadrature_discrepancy": round(worst, 9),
            "settings_inside_all_four_clock_bounds": sum(
                clock_residual(r, kinetic) <= PHASE_RADIUS for r in rows),
            "predicted_speed": round(v, 9),
            "settings_inside_current_bounds": sum(r.speed[0] <= v <= r.speed[1] for r in rows),
        })
    # cos and sin are 1-Lipschitz. A frequency perturbation of delta
    # perturbs any clock quadrature by at most 4 delta at these exposures.
    worst = max(clock_residual(r, 1 - math.cos(r.p)) for r in exchange)
    slack = PHASE_RADIUS - worst
    if slack <= 0:
        raise ValueError("No open clock box certified around the cosine law")
    return {
        "frequency_period": "8 pi", "signed_mean_radius": round(PHASE_RADIUS, 9),
        "explicit_alias_speed_parameter": c, "explicit_alias_rest_energy": rest,
        "explicit_alias_by_momentum": witness,
        "distinct_momentum_magnitudes": len({Fraction(abs(r.mode), r.n) for r in exchange}),
        "minimum_raw_clock_slack": round(slack, 9),
        "guaranteed_open_frequency_halfwidth": math.floor(1e8 * slack / 4) / 1e8,
        "largest_measured_p_times_upper_speed": math.ceil(1e8 * max(r.p*r.speed[1] for r in exchange)) / 1e8,
    }


def result():
    data = load()
    exchange = [r for r in data if r.panel == "exchange"]
    training = [r for r in exchange if r.board == "l13" and abs(r.mode) == 1]
    held = [r for r in exchange if r not in training]
    source = [r for r in exchange if r.board == "l13"]
    target = [r for r in exchange if r.board == "l202"]
    low, high = bandwidth(source, use_current=False)
    if low > high:
        raise ValueError("Level 13 clocks disagree")
    fixed = (low + high) / 2
    fit = bandwidth(training, use_current=False)
    if not accepted(fit):
        raise ValueError("Low-mode clocks disagree")
    bands = {}
    for board in FIXTURES:
        records = [r for r in exchange if r.board == board]
        bands[board] = {
            "parabolic_clock_and_current": first_failure(records, lambda b: bandwidth(b, parabolic=True)),
            "relativistic_clock_only": first_failure(records, shell_rest),
        }
    controls = {}
    for panel, rest in PANELS.items():
        if rest is None:
            continue
        records = [r for r in data if r.panel == panel]
        def contains_both(r):
            total = math.hypot(rest, 0.8 * r.p)
            kinetic = total - rest
            speed = 0.8**2 * r.p / total
            return r.energy[0] <= kinetic <= r.energy[1] and r.speed[0] <= speed <= r.speed[1]
        controls[panel] = {"settings": len(records), "input_inside_both": sum(map(contains_both, records)),
                           "joint_clock_rest_interval": rounded(shell_rest(records))}
    full = bandwidth(exchange)
    if not accepted(full) or full[0] <= 0:
        raise ValueError("Cosine band fails common-amplitude test")
    return {
        "settings": len(data), "simultaneous_pointer_error_budget": 0.01,
        "training_clocks": len(training), "level13_low_mode_clock_amplitude": rounded(fit),
        "held_settings": len(held),
        "held_jointly_compatible_with_training": accepted(intersect(fit, bandwidth(held))),
        "level13_all_clocks_midpoint": round(fixed, 9),
        "level202_fixed_clock_and_current_hits": sum(bandwidth([r])[0] <= fixed <= bandwidth([r])[1] for r in target),
        "level202_settings": len(target),
        "pooled_clock_and_current_amplitude": rounded(full),
        "inverse_curvature_in_ring_units": rounded((1 / full[1], 1 / full[0])),
        "common_period_in_port_steps": math.lcm(*(r.n for r in exchange)),
        "first_band_failures": bands, "calibration_panels": controls,
        "commensurate_clocks": clock_aliases(exchange),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="compare against the deposited result")
    args = parser.parse_args()
    measured = result()
    if args.verify:
        if not matches(HERE / "result.json", measured):
            raise SystemExit("Collider dispersion result differs")
        print(f"Verified clock, translation and current on {measured['settings']} ring settings")
    else:
        print(json.dumps(measured, indent=2, allow_nan=False))


COUNTER_DIGEST = "74352476f9d209e36d6f85d17c48de61ccb9ae6f9b9a071bcf09ee641e8b8e9c"

if __name__ == "__main__":
    main()
