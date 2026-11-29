"""Reduce the published source, receiver, independent clock and surface records (stdlib)."""

import argparse
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ALPHA = 0.01
COMPARISONS = 2**18
CHI = (1, -1, -1, 1)


def radius(n):
    return math.sqrt(math.log(2 * COMPARISONS / ALPHA) / (2 * n))


def frequencies(xs, n):
    assert all(type(v) is int and v >= 0 for v in xs) and sum(xs) == n
    return [v / n for v in xs]


def source(rows, n):
    assert len(rows) == 9 and all(len(x) == 4 for x in rows)
    return frequencies(list(map(sum, zip(*rows, strict=True))), n)


def clock_error(bank, times, n):
    error = 0
    for (z, y), t in zip(bank, times, strict=True):
        assert 0 <= z <= n and 0 <= y <= n
        z, y = 2 * z / n - 1, 2 * y / n - 1
        off = math.remainder(math.atan2(y, z) - t, 2 * math.pi)
        # Two measured quadratures bound the angle, with complete turns counted by appointments.
        error = max(
            error, abs(off) + math.asin(2 * math.sqrt(2) * radius(n) / math.hypot(y, z))
        )
    return error + 2e-12


def pair_frequencies(raw, q, n):
    scores = (
        [0, 1]
        if q == 2
        else [v for j in range(32) for v in (0, -4 * math.cos(2 * math.pi * j / 32))]
    )
    weights = frequencies(raw, n)
    assert len(weights) == len(scores) ** 2
    out = []
    for i, j in product((0, 1), repeat=2):
        left, right = ([[x, 1 - x][k] for x in scores] for k in (i, j))
        out.append(
            math.fsum(
                p * a * b
                for p, (a, b) in zip(weights, product(left, right), strict=True)
            )
        )
    return out


def around(x, r):
    return [x - r, x + r]


def rare_event_interval(count, n, phase, speed):
    """Invert both binomial Chernoff tails, then allow a bounded change of clock phase."""
    obs = count / n
    budget = math.log(2 * COMPARISONS / ALPHA) / n

    def divergence(p):
        if p in (0, 1):
            return 0 if obs == p else math.inf
        # log1p is accurate even when the rest-event probability is almost one.
        return (obs * math.log(obs / p) if obs else 0) + (
            (1 - obs) * (math.log1p(-obs) - math.log1p(-p)) if obs < 1 else 0
        )

    ends = []
    for outer in (0.0, 1.0):
        inner = obs
        for _ in range(56):
            mid = (outer + inner) / 2
            if divergence(mid) > budget:
                outer = mid
            else:
                inner = mid
        # The probability-angle speed of an event is bounded by the energy deviation.
        angle = (
            math.asin(math.sqrt(outer)) + (-1 if len(ends) == 0 else 1) * phase * speed
        )
        ends.append(math.sin(min(math.pi / 2, max(0, angle))) ** 2)
    return [max(0, ends[0] - 1e-9), min(1, ends[1] + 1e-9)]


def modular_bounds(reference, dense, err):
    """Bound sum (reference - dense)*log(reference), allowing unequal empirical marginals."""
    low = high = 0
    for r, d in zip(reference, dense, strict=True):
        assert 0 < r - err <= r + err < 1
        choices = [
            x * math.log(y) for x, y in product(around(r - d, 2 * err), around(r, err))
        ]
        low += min(choices)
        high += max(choices)
    return [low, high]


def timed_reads(rec, calibration, clock):
    n = rec["source_starts"]
    a = rec["arrival_starts"]
    out = {}
    for price, panel in rec["price"].items():
        k = int(price)
        sources, routes, parked = {}, {}, {}
        for label, bins in panel["parked_clock"].items():
            mean = sum(i * p for i, p in enumerate(frequencies(bins, a)))
            error = 15 * radius(a) + 15 * (k + 1) * clock + 1e-8
            expected = k + 0.5 if label == "write" else 0
            assert abs(mean - expected) <= error
            parked[label] = around(mean, error)
        for probe, arms in panel["tomography"].items():
            q = int(probe)
            # Crossing score at most four. For a one-body passage |dp/dt| <= (k+1)/2.
            # Independent local scores have ideal conditional means in [0,1].
            bias = 2 * (k + 1) * clock if q == 1 else clock / 2
            err = (50 if q == 1 else 1) * radius(n) + 2 * bias + bias**2 + 5e-7
            freq = {}
            for arm, bank in arms.items():
                assert bank["starts"] == n
                original = source(bank["by_delay"], n)
                freq[arm] = pair_frequencies(bank["paired_terminal"], q, n)
                assert max(
                    abs(x - y) for x, y in zip(freq[arm], original)
                ) <= err + radius(n)
                assert max(
                    abs(x - y) for x, y in zip(freq[arm], calibration[arm])
                ) <= err + radius(n)
            s = modular_bounds(freq["sparse"], freq["dense"], err)
            assert s[0] > 0
            sources[probe] = dict(
                frequencies=freq, each_frequency_radius=err, modular_derivative_nats=s
            )
        for probe, v in panel["route"].items():
            q = int(probe)
            fitted = [[j / a for j in row] for row in v["local_calibrations"]]
            local_err = radius(a) + (k + 1) * clock / 2 + 1e-9
            held = {}
            for arm, bank in v["banks"].items():
                source(bank["by_delay"], a)
                measured = frequencies(bank["terminal_ports"], a)
                prob = calibration[arm]
                forecast = sum(
                    p * fitted[0][i] * fitted[0][0] * fitted[1][j]
                    for p, (i, j) in zip(prob, product(range(2), repeat=2), strict=True)
                )
                width = 4 * radius(n) + 3 * local_err + 1e-8
                # Fresh held and calibration exposures can each differ from the nominal clock.
                held_err = radius(a) + 3 * (k + 1) * clock / 2 + 1e-8
                assert abs(forecast - measured[-1]) <= width + held_err
                held[arm] = dict(
                    forecast=around(forecast, width),
                    far_probability=around(measured[-1], held_err),
                )
            sparse, dense = (
                v["banks"][arm]["terminal_ports"][-1] / a for arm in ("sparse", "dense")
            )
            delta = around(sparse - dense, 2 * held_err)
            # Sensitivity predicted by ordinary single-contact calibration in all three orientations.
            factors = [
                fitted[0][0] - fitted[0][1],
                fitted[1][0] - fitted[1][1],
                fitted[0][0],
            ]
            lo = math.prod(
                x - (local_err if j == 2 else 2 * local_err)
                for j, x in enumerate(factors)
            )
            hi = math.prod(
                x + (local_err if j == 2 else 2 * local_err)
                for j, x in enumerate(factors)
            )
            assert lo > 0 and delta[0] > 0
            cov = [delta[0] / hi, delta[1] / lo]
            assert cov[0] < 51 / 1024 < cov[1]
            routes[probe] = dict(
                by_source=held, sparse_minus_dense=delta, inferred_covariance=cov
            )
        out[price] = dict(
            ordinary_energy=parked, shared_mask=sources, three_contacts=routes
        )
    return out


def free_reads(raw, calibration, n, clock):
    a = raw["starts"]
    # ||L/2|| <= 6. Each of two replacements has norm <= (k+1)+(4k+1).
    # A common phase drops out. 100 covers the resulting event probability speed.
    event_err = radius(a) + 100 * clock + 1e-8
    pred_err = 4 * radius(n) + event_err
    out = {}
    for board, panels in raw["panels"].items():
        measured = {}
        for probe, reader in panels["readers"].items():
            cal = [
                [frequencies(row, a) for row in mask] for mask in reader["calibration"]
            ]
            enrolments = 0
            far = {}
            for j, t in enumerate(raw["times"]):
                far_probs = {}
                for arm, rows in reader["held"].items():
                    source(rows[j]["by_delay"], a)
                    observed = frequencies(rows[j]["terminal"], a)
                    forecast = [
                        math.fsum(
                            x * p for x, p in zip(f, calibration[arm], strict=True)
                        )
                        for f in zip(*(m[j] for m in cal), strict=True)
                    ]
                    assert len(observed) == len(forecast)
                    assert all(
                        abs(x - y) <= event_err + pred_err
                        for x, y in zip(observed, forecast)
                    )
                    enrolments += len(observed)
                    # For doubles, sharp launch and a fixed mask leave only blank
                    # nearest-neighbour hops, each with matrix element -1/2.
                    speed = math.sqrt(1.5) if probe == "2" else 100
                    far_probs[arm] = rare_event_interval(
                        rows[j]["terminal"][-1], a, clock, speed
                    )
                s, d = far_probs["sparse"], far_probs["dense"]
                far[str(t)] = [s[0] - d[1], s[1] - d[0]]
            measured[probe] = dict(
                receiver_comparisons=enrolments, far_sparse_minus_dense=far
            )
        out[board] = measured
    return out


def added_matter(raw, clock):
    n = raw["starts"]
    out = {}
    for level, board in raw["boards"].items():
        links = board["seam_count"]
        means, energy = {}, {}
        for arm, v in board["banks"].items():
            freq = frequencies(v["installed"], n)
            original = source(v["by_delay"], n)
            added = v["additional_writes"] / n
            assert (
                abs(
                    sum(
                        (i + j) * (a - b)
                        for (i, j), a, b in zip(
                            product(range(2), repeat=2), freq, original, strict=True
                        )
                    )
                    - added
                )
                < 1e-12
            )
            energy[arm] = sum(
                j * p for j, p in enumerate(frequencies(v["energy_counts"], n))
            )
            # Two independently read parked work clocks, with spectrum in [0,30].
            energy_err = 30 * radius(n) + 2 * 15 * 9 * clock + 1e-8
            assert abs(
                8.5
                * sum(
                    (i + j) * p
                    for (i, j), p in zip(product(range(2), repeat=2), freq, strict=True)
                )
                - energy[arm]
            ) <= energy_err + 17 * radius(n)
            means[arm] = {}
            for vcount, click in v["boundary_clicks"].items():
                areas = list(map(Fraction, board["areas"][vcount]))
                ref = sum(f * float(a) for f, a in zip(freq, areas, strict=True))
                lo, hi = rare_event_interval(click, n, 0, 0)
                # Uniform-address sampling uses a 40-bit grid across all links.
                read = [
                    max(0, lo * links - links**2 / 2**40),
                    hi * links + links**2 / 2**40,
                ]
                # The reference uses measured mixture weights on this very cohort.
                # Independently bounding all four original cohort fractions also covers their noise.
                assert (
                    read[0] - 4 * max(areas) * radius(n)
                    <= ref
                    <= read[1] + 4 * max(areas) * radius(n)
                )
                means[arm][vcount] = read
        changes = {}
        for arm in ("dense", "ordinary_left", "ordinary_right"):
            changes[arm] = dict(
                energy_minus_sparse=around(
                    energy[arm] - energy["sparse"], 2 * energy_err
                ),
                fixed_volume_area_minus_sparse={},
            )
            for vol, (lo, hi) in means[arm].items():
                slo, shi = means["sparse"][vol]
                changes[arm]["fixed_volume_area_minus_sparse"][vol] = [
                    lo - shi,
                    hi - slo,
                ]
        out[level] = dict(centre=board["centre"], changes=changes)
    return out


def reduce(records, passive, interventions):
    n = records["source_starts"]
    times = [2 * math.pi * j / 32 for j in range(32)]
    clock = clock_error(records["clock"], times, records["clock_starts"])
    flight_clock = clock_error(
        records["flight_clock"], passive["times"], records["clock_starts"]
    )
    calibration = {arm: source(bank, n) for arm, bank in records["source"].items()}
    c = 51 / 1024
    for arm, values in calibration.items():
        assert all(
            abs(x - (0.25 + (c * d if arm == "sparse" else 0))) <= radius(n) + 1e-10
            for x, d in zip(values, CHI, strict=True)
        )
    readings = timed_reads(records, calibration, clock)
    balls = {}
    for level, board in records["boards"].items():
        survey = board["survey"]
        for scout in board["scouts"]:
            assert scout["open_count"] == scout["links"] - sum(scout["mask"])
            scout_error = (
                8 * radius(32 * records["scout_starts_per_single_tick"]) + 18 * clock
            )
            assert (
                min(
                    scout["single_min_threshold_margin"],
                    scout["double_min_threshold_margin"],
                )
                > scout_error
            )
        for example in survey["witnesses"].values():
            areas = list(map(Fraction, example["areas"]))
            w = sum(s * x for s, x in zip(CHI, areas, strict=True))
            assert w == Fraction(example["W"])
        balls[level] = survey
    s = 2 * c * math.log(307 / 205)
    assert all(
        src["modular_derivative_nats"][0] < s < src["modular_derivative_nats"][1]
        for p in readings.values()
        for src in p["shared_mask"].values()
    )
    return dict(
        simultaneous_coverage=1 - ALPHA,
        comparisons_budget=COMPARISONS,
        contact_clock_max_radians=clock,
        flight_clock_max_radians=flight_clock,
        source_records=calibration,
        exact_mask_covariance=c,
        exact_modular_derivative_nats=s,
        source_pointer_modular_derivative=modular_bounds(
            calibration["sparse"], calibration["dense"], radius(n) + 1e-10
        ),
        ordinary_readers=readings,
        free_flight=free_reads(passive, calibration, n, flight_clock),
        fixed_volume=balls,
        ordinary_interventions=added_matter(interventions, clock),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    def load(name):
        return json.loads((HERE / name).read_text())
    result = reduce(
        load("records.json"), load("passive.json"), load("interventions.json")
    )
    blob = json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.write:
        (HERE / "analysis.json").write_text(blob)
    elif (HERE / "analysis.json").read_text() != blob:
        raise ValueError(
            "Published aperture analysis differs from the independent reduction."
        )
    print(
        "Verified all source and clock banks, held ordinary receivers and fixed-volume witnesses."
    )
