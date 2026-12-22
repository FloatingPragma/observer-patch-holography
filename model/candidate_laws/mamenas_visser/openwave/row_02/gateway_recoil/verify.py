"""Decode reciprocal link kicks and the independent guide clock from public counts."""

import gzip
import json
from hashlib import sha256
from itertools import combinations, product
from math import cos, log, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
KICKS = ("positive", "zero", "negative")
WIDTHS = {
    "charge_x": 3,
    "charge_y": 3,
    "reference_x": 3,
    "reference_y": 3,
    "guide_clock": 3,
    "copied_y": 5,
    "local_clock": 7,
    "onward": 7,
}
ROUNDING = 2e-12


def unpack(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def radius(size, family, width=1):
    assert size > 0
    return width * sqrt(log(2 * family / 0.01) / (2 * size)) + ROUNDING


def count_total(row, width):
    assert len(row) == width
    assert all(type(n) is int and n >= 0 for n in row)
    return sum(row)


def readout(pair, family):
    plus, minus = pair
    n = plus + minus
    assert n > 0
    point = (plus - minus) / n
    error = radius(n, family, width=2)
    return {
        "mean": point,
        "interval": (max(-1, point - error), min(1, point + error)),
        "n": n,
    }


def add(*intervals):
    return sum(v[0] for v in intervals), sum(v[1] for v in intervals)


def scale(interval, factor):
    return tuple(sorted(factor * value for value in interval))


def mul(a, b):
    terms = [x * y for x, y in product(a, b)]
    return min(terms), max(terms)


def square(a):
    low, high = sorted(value**2 for value in a)
    return (0 if a[0] <= 0 <= a[1] else low), high


def intersects(one, other):
    assert max(one[0], other[0]) <= min(one[1], other[1]) + ROUNDING


def ref_rotation(base, kicked):
    """Independently compare the kicked and parked complex reference readings."""
    x0, y0 = (base[f"reference_{axis}"]["interval"] for axis in ("x", "y"))
    x1, y1 = (kicked[f"reference_{axis}"]["interval"] for axis in ("x", "y"))
    low, high = add(square(x0), square(y0))
    assert low > 0
    inverse = (1 / high, 1 / low)
    return (
        mul(add(mul(x1, x0), mul(y1, y0)), inverse),
        mul(add(mul(y1, x0), scale(mul(x1, y0), -1)), inverse),
    )


def clock_standards(calibrations, starts, family):
    assert len(calibrations) == 2
    max_error = 0
    for station in calibrations:
        assert set(station) == {"symmetric", "antisymmetric"}
        for basis, temporal in station.items():
            assert set(temporal) == {"zero", "half", "full"}
            for step, time in (("zero", 0.0), ("half", pi / 2), ("full", pi)):
                assert len(temporal[step]) == 2
                known = (1.0, 0.0) if basis == "symmetric" else (cos(time), -sin(time))
                for pair, expected in zip(temporal[step], known, strict=True):
                    assert count_total(pair, 2) == starts
                    result = readout(pair, family)
                    intersects(result["interval"], (expected, expected))
                    max_error = max(max_error, abs(result["mean"] - expected))
    return max_error


def parse_meter(rows, width, history, starts):
    assert len(rows) == len(history)
    total = 0
    for row, event in zip(rows, history, strict=True):
        total += count_total(row, width)
        if event[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    assert total == starts
    keep = tuple(
        sum(
            row[i]
            for row, event in zip(rows, history, strict=True)
            if event[-1] == "arrival"
        )
        for i in range(1, width)
    )
    assert sum(keep) > 0
    return keep


def copied_controls(rows, history, family):
    pooled_upper = history_upper = 0.0
    for j in (1, 3):
        totals = [0, 0]
        for row, event in zip(rows, history, strict=True):
            if event[-1] != "arrival":
                continue
            pair = row[j : j + 2]
            if sum(pair):
                # Resolve the null even after conditioning on the public
                # gateway history and the copied exit site separately.
                bounds = readout(pair, family)["interval"]
                intersects(bounds, (0.0, 0.0))
                history_upper = max(history_upper, *map(abs, bounds))
            totals[0] += pair[0]
            totals[1] += pair[1]
        bounds = readout(totals, family)["interval"]
        intersects(bounds, (0.0, 0.0))
        pooled_upper = max(pooled_upper, *map(abs, bounds))
    return pooled_upper, history_upper


def read_launch(launch, history, onward, starts, family, q):
    assert set(launch) == set(KICKS)
    meters = {key: width for key, width in WIDTHS.items() if onward or key != "onward"}
    recorded = {}
    max_copied = max_copied_by_history = 0.0
    min_far = starts
    for label in KICKS:
        assert set(launch[label]) == set(meters)
        entries = {}
        for meter, width in meters.items():
            raw = launch[label][meter]
            keep = parse_meter(raw, width, history, starts)
            min_far = min(min_far, sum(keep))
            if meter in {"copied_y", "local_clock", "onward"}:
                continue
            entries[meter] = readout(keep, family)
        pooled, by_history = copied_controls(launch[label]["copied_y"], history, family)
        max_copied = max(max_copied, pooled)
        max_copied_by_history = max(max_copied_by_history, by_history)
        angle = {"positive": -q, "zero": 0.0, "negative": q}[label]
        for axis, expected in (("x", cos(angle)), ("y", sin(angle))):
            intersects(entries[f"reference_{axis}"]["interval"], (expected, expected))
        recorded[label] = entries

    zero = recorded["zero"]
    intersects(zero["charge_y"]["interval"], (0.0, 0.0))
    for label, reads in recorded.items():
        intersects(reads["guide_clock"]["interval"], reads["charge_x"]["interval"])
        if label == "zero":
            continue
        # The reference plate is conjugate to the corresponding charge plate.
        a, b = ref_rotation(zero, reads)
        x0, y0 = (zero[f"charge_{axis}"]["interval"] for axis in ("x", "y"))
        predicted_x = add(mul(x0, a), mul(y0, b))
        predicted_y = add(mul(y0, a), scale(mul(x0, b), -1))
        intersects(reads["charge_x"]["interval"], predicted_x)
        intersects(reads["charge_y"]["interval"], predicted_y)
        shift = scale(
            add(
                zero["guide_clock"]["interval"],
                scale(reads["guide_clock"]["interval"], -1),
            ),
            0.5,
        )
        guide_forecast = scale(mul(x0, add((1.0, 1.0), scale(a, -1))), 0.5)
        intersects(shift, guide_forecast)
        assert shift[0] > 0
        reads["energy"] = shift
        handedness = 1 if label == "positive" else -1
        assert scale(reads["charge_y"]["interval"], handedness)[0] > 0
        assert scale(reads["reference_y"]["interval"], -handedness)[0] > 0
    intersects(recorded["positive"]["energy"], recorded["negative"]["energy"])

    native_worst = {}
    for meter in ("local_clock", "onward") if onward else ("local_clock",):
        # The independent kick settings within one launch share the same
        # preparation. Keep every original-start cell, including all refusals.
        difference = max(
            abs(x - y) / starts
            for u, v in combinations(KICKS, 2)
            for a, b in zip(launch[u][meter], launch[v][meter], strict=True)
            for x, y in zip(a, b, strict=True)
        )
        error = 2 * radius(starts, family)
        assert difference <= error
        native_worst[meter] = (difference, difference + error)

    return {
        "min_far": min_far,
        "charge": min(
            scale(recorded[label]["charge_y"]["interval"], sign)[0]
            for label, sign in (("positive", 1), ("negative", -1))
        ),
        "reference": min(
            scale(recorded[label]["reference_y"]["interval"], sign)[0]
            for label, sign in (("positive", -1), ("negative", 1))
        ),
        "guide": (
            min(recorded[k]["energy"][0] for k in ("positive", "negative")),
            max(recorded[k]["energy"][1] for k in ("positive", "negative")),
        ),
        "copied_abs_upper": max_copied,
        "copied_history_abs_upper": max_copied_by_history,
        "native_worst": native_worst,
    }


def read():
    data = unpack(HERE / "records.json.gz")
    formation = HERE.parent.parent / "row_11/held_daughter_order/sources.json.gz"
    source = HERE.parent / "charged_gateway_phase/gateway_sources.json.gz"
    prior_exit = HERE.parent / "gateway_exit_fringe/records.json.gz"
    prior_continuation = HERE.parent / "gateway_exit_continuation/records.json.gz"
    assert data["design_sha256"] == digest(HERE / "DESIGN.md")
    assert (
        data["formation_excerpt_sha256"]
        == sha256(gzip.decompress(formation.read_bytes())).hexdigest()
    )
    assert data["gateway_sources_sha256"] == digest(source)
    assert data["earlier_exit_sha256"] == digest(prior_exit)
    starts, family = data["shots"], data["family"]
    assert (starts, family) == (2**25, 2**22)
    assert abs(data["phase"] - pi / 4) < ROUNDING and data["guide_unit_gap"] == 1
    assert len(set(data["seeds"])) == len(data["seeds"]) == 2
    calibration_error = clock_standards(data["clock_calibrations"], starts, family)
    before = {tuple(row["source"]): row for row in unpack(prior_exit)["donors"]}
    continuation = {
        tuple(row["source"]): row for row in unpack(prior_continuation)["donors"]
    }
    assert len(data["donors"]) == len(before) == len(continuation) == 240
    assert (
        {tuple(row["source"]) for row in data["donors"]}
        == set(before)
        == set(continuation)
    )
    count_budget = 24
    refusals = {}
    onward_count = 0
    completed = []
    for row in data["donors"]:
        tag = tuple(row["source"])
        expected = before[tag]
        if "refusal" in expected:
            assert row["refusal"] == expected["refusal"] == continuation[tag]["refusal"]
            assert set(row) == {"source", "refusal"}
            refusals[row["refusal"]] = refusals.get(row["refusal"], 0) + 1
            continue
        history = row["history"]
        assert history == expected["history"] == continuation[tag]["history"]
        assert tuple(row["exit_seam"]) == tuple(expected["exit_seam"])
        next_seam = continuation[tag]["onward_seam"]
        wanted = (
            next(p for p in next_seam if p != expected["exit_port"])
            if next_seam
            else None
        )
        assert row["onward_port"] == wanted
        onward_count += wanted is not None
        assert len(row["stations"]) == 2
        for station_index, station in enumerate(row["stations"]):
            assert len(station) == 2
            for launch_index, launch in enumerate(station):
                result = read_launch(
                    launch, history, wanted is not None, starts, family, data["phase"]
                )
                completed.append((tag, station_index, launch_index, result))
                # Count every primitive history cell plus the independently
                # normalized averages and copied-site conditioned means.
                count_budget += 3 * (
                    len(history)
                    * (
                        sum(WIDTHS.values())
                        - (0 if wanted is not None else WIDTHS["onward"])
                        + 2
                    )
                    + 7
                )
    assert count_budget <= family
    assert len(completed) == 4 * (len(before) - sum(refusals.values()))
    assert len(completed) // 4 == 197 and onward_count == 182
    assert sum(refusals.values()) == 43

    def range_for(meter):
        values = (
            row["native_worst"][meter]
            for _, _, _, row in completed
            if meter in row["native_worst"]
        )
        return list(map(max, zip(*values, strict=True)))

    return {
        "eligible_exits": len(completed) // 4,
        "onward_contacts": onward_count,
        "refusals": refusals,
        "primitive_count_budget": count_budget,
        "minimum_far": min(row["min_far"] for _, _, _, row in completed),
        "minimum_resolved_charge_y": min(row["charge"] for _, _, _, row in completed),
        "minimum_resolved_reference_y": min(
            row["reference"] for _, _, _, row in completed
        ),
        "guide_unit_increment_bounds": [
            min(row["guide"][0] for _, _, _, row in completed),
            max(row["guide"][1] for _, _, _, row in completed),
        ],
        "max_copied_abs_y_upper": max(
            row["copied_abs_upper"] for _, _, _, row in completed
        ),
        "max_copied_per_history_abs_y_upper": max(
            row["copied_history_abs_upper"] for _, _, _, row in completed
        ),
        "local_clock_point_and_upper": range_for("local_clock"),
        "onward_point_and_upper": range_for("onward"),
        "max_clock_calibration_residual": calibration_error,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
