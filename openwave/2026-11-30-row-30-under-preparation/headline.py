"""Read-only standard-library replay of the prepared OW-30 count comparisons."""

import argparse
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHOTS = 2**38
STOPS = ("1", "2", "4")
RADIUS = math.sqrt(2 * math.log(2 * 10_000 / 0.01) / SHOTS) + 1e-12
ARMS = ("time", "bypass", "terminal_path_read")


def signed_count(counts):
    if len(counts) != 8 or sum(counts) != SHOTS:
        raise ValueError("expected all eight outcomes and the original-start denominator")
    if any(type(count) is not int or count < 0 for count in counts):
        raise ValueError("expected nonnegative integer counts")
    return (counts[0] - counts[1]) / SHOTS


def ratio_interval(numerator, denominator):
    if denominator[0] <= 0:
        raise ValueError("the measured gain interval must be positive")
    edges = [n / d for n in numerator for d in denominator]
    return min(edges), max(edges)


def intersect(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def phase_intervals(polarizations, gain_counts):
    if len(polarizations) != 2:
        raise ValueError("expected two equally weighted polarization banks")
    intervals = [(0.0, math.pi)]
    for stop in STOPS:
        t = int(stop)
        means = []
        for polarization in polarizations:
            bank = polarization[stop]
            means.append(signed_count(bank["X"]))
            signed_count(bank["Y"])
        raw = sum(means) / 2
        gain = signed_count(gain_counts[stop])
        lo, hi = ratio_interval((raw - RADIUS, raw + RADIUS), (gain - RADIUS, gain + RADIUS))
        if lo > 1 or hi < -1:
            return []
        first, last = math.acos(min(1.0, hi)), math.acos(max(-1.0, lo))
        branches = []
        for winding in range(-t, t + 1):
            turn = math.tau * winding
            branches.extend((((turn + first) / t, (turn + last) / t),
                             ((turn - last) / t, (turn - first) / t)))
        intervals = [(max(a[0], b[0]), min(a[1], b[1]))
                     for a in intervals for b in branches if intersect(a, b)]
    merged = []
    for lo, hi in sorted(intervals):
        if merged and lo <= merged[-1][1] + 1e-14:
            merged[-1] = (merged[-1][0], max(hi, merged[-1][1]))
        else:
            merged.append((lo, hi))
    return merged


def predictions(bank, mode, size):
    g = bank["rest"]["per_visit"]
    duration = bank["clock"]["per_visit"]
    pulse = bank["pulse"]["links_per_visit"]
    q_bounds = mode["space"]["q"]
    q = (0.0 if q_bounds[0] <= 0 <= q_bounds[1] else min(map(abs, q_bounds)),
         max(map(abs, q_bounds)))
    if g[0] <= 0 or g[1] + q[1] >= math.pi:
        raise ValueError("calibration outside the declared phase domain")
    # The four corners include the crossing of cos(q)=0 at the upper windings.
    edges = [math.acos(math.cos(x) * math.cos(y)) for x in g for y in q]
    finite = (min(edges), max(edges))
    m = ratio_interval(g, duration)
    c = ratio_interval(tuple(v / size for v in pulse), duration)
    k = tuple(v * size for v in q)
    ordinary = tuple(m[i]**2 + (c[i] * k[i])**2 for i in (0, 1))
    parabola = (m[0] + (c[0] * k[0])**2 / (2 * m[1]),
                m[1] + (c[1] * k[1])**2 / (2 * m[0]))
    r = math.hypot(g[1], q[1])
    remainder = (g[1] * q[1])**2 * r / (3 * math.sin(r) * duration[0]**2)
    speed_error = (k[1] / (size * duration[0]))**2 * max(abs(v**2 - 1) for v in pulse)
    return finite, ordinary, parabola, (-remainder - speed_error, speed_error)


def replay(record, primary_arm):
    if record["schema"] != "oph.mv.row30.native-record.v1":
        raise ValueError("unexpected source receipt format")
    if record["stops"] != [1, 2, 4] or set(record["labs"]) != {"300431", "300433"}:
        raise ValueError("missing declared stops or laboratories")
    totals = dict(comparisons=0, finite=0, bounded_ordinary=0, exact_ordinary=0,
                  parabola=0, bypass=0, position_read_single_frequency=0)
    for boards in record["labs"].values():
        if set(boards) != {"0", "1", "2"}:
            raise ValueError("missing a declared federation")
        for level, bank in boards.items():
            size = 8 * 2**int(level)
            expected_modes = {str(w) for w in (0, 1, -1, 2, size // 4)}
            if set(bank["modes"]) != expected_modes:
                raise ValueError("changing the held winding selection changes the claim")
            for winding, mode in bank["modes"].items():
                phases = {name: phase_intervals(mode[name]["by_polarization"],
                                                bank["vacuum_mark_gain_counts"])
                          for name in ARMS}
                if winding == "0":
                    continue
                totals["comparisons"] += 1
                finite, ordinary, parabola, error = predictions(bank, mode, size)
                measured = phases[primary_arm]
                totals["finite"] += len(measured) == 1 and intersect(measured[0], finite)
                totals["bypass"] += any(intersect(p, finite) for p in phases["bypass"])
                totals["position_read_single_frequency"] += bool(phases["terminal_path_read"])
                if len(measured) == 1:
                    omega = ratio_interval(measured[0], bank["clock"]["per_visit"])
                    squared = tuple(x**2 for x in omega)
                    residual = (squared[0] - ordinary[1], squared[1] - ordinary[0])
                    totals["bounded_ordinary"] += intersect(residual, error)
                    totals["exact_ordinary"] += intersect(squared, ordinary)
                    totals["parabola"] += intersect(omega, parabola)
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", type=Path, default=HERE / "evidence/native-record-results.json")
    parser.add_argument("--arm", choices=ARMS, default="time", help="substitute an archived competing instrument")
    args = parser.parse_args()
    summary = replay(json.loads(args.records.read_bytes()), args.arm)
    print(json.dumps(summary, indent=2))
    expected = dict(comparisons=22, finite=22, bounded_ordinary=22, exact_ordinary=5,
                    parabola=0, bypass=0, position_read_single_frequency=0)
    if summary != expected:
        raise SystemExit("prepared circuit comparison failed")


if __name__ == "__main__":
    main()
