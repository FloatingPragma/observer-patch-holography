"""Check repeated native return counts and predict the clock from Cartesian references."""

from cmath import phase
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHOTS = 2**48
FAMILY = 2**22
ROUNDING = 2e-12
LOG_FAMILY = log(2 * FAMILY / 0.01)
STOPS = ("0", "1", "2")
ARMS = ("active", "parked")
PREPARATIONS = ("even", "odd", "quarter", "held")
READS = (
    "clock_x",
    "clock_y",
    "opposite_x",
    "opposite_y",
    "line0_x",
    "line0_y",
    "line1_x",
    "line1_y",
    "rail_x",
    "rail_y",
    "rail_z",
)
FAILURES = ("flip_left", "flip_right", "flip_both", "stay")
COLORS = tuple(permutations(range(3)))
SLOTS = ((0, 1), (1, 2), (2, 1), (1, 0))


def sha(raw):
    return sha256(raw).hexdigest()


def total(row, width):
    assert len(row) == width
    assert all(type(value) is int and value >= 0 for value in row)
    return sum(row)


def interval(centre, width):
    return centre - width, centre + width


def add(*parts):
    return sum(i[0] for i in parts), sum(i[1] for i in parts)


def scale(part, factor):
    return tuple(sorted(v * factor for v in part))


def difference(a, b):
    return add(a, scale(b, -1))


def multiply(a, b):
    bounds = [v * w for v, w in product(a, b)]
    return min(bounds), max(bounds)


def absolute(part):
    return max(map(abs, part))


def lower_abs(part):
    return 0.0 if part[0] <= 0 <= part[1] else min(map(abs, part))


def overlaps(a, b):
    assert max(a[0], b[0]) <= min(a[1], b[1]) + ROUNDING


def contains(bounds, expected):
    overlaps(bounds, (expected, expected))


def radius(n, width=1):
    assert n > 0
    return width * sqrt(LOG_FAMILY / (2 * n))


def binomial(count, n):
    """Invert a two-sided Bernstein bound using the observed bin frequency."""
    assert 0 <= count <= n and n > 0
    p = count / n
    a = 2 * LOG_FAMILY / n
    b = a / 3
    width = b + a / 2 + sqrt(a * (p + b + a / 4))
    return max(0.0, p - width), min(1.0, p + width)


def sign_pair(row):
    assert total(row, 2) == SHOTS
    point = (row[0] - row[1]) / SHOTS
    return point, interval(point, radius(SHOTS, width=2))


def clear_swap(values, images):
    return sum(
        (value.conjugate() * values[image]).real
        for value, image in zip(values, images, strict=True)
    )


def clear_calibration(records, sign):
    indexed = {(r["stage"], r["lane"]): r for r in records}
    assert len(indexed) == len(records) == 16
    assert set(indexed) == set(product(range(1, 9), range(2)))
    maximum = 0.0
    before_reverse = []
    for lane in range(2):
        values = [1 + 0j] + [0j] * (len(COLORS) - 1)
        for stage, (source, target) in enumerate(SLOTS * 2, start=1):
            order = list(range(3))
            order[source], order[target] = target, source
            swapped = [COLORS.index(tuple(color[i] for i in order)) for color in COLORS]
            row = indexed[stage, lane]
            angles = row["phases"]
            assert len(angles) == 3
            assert all(-ROUNDING <= a <= pi + ROUNDING for a in angles)
            before = clear_swap(values, swapped)
            _, before_interval = sign_pair(row["before"])
            _, after_interval = sign_pair(row["after"])
            contains(before_interval, before)
            if stage == 3:
                contains(before_interval, sign)
                before_reverse.append(before_interval)
            values = [
                value * complex(cos(angles[color[target]]), sin(angles[color[target]]))
                for value, color in zip(values, COLORS, strict=True)
            ]
            assert abs(clear_swap(values, swapped)) < ROUNDING
            contains(after_interval, 0.0)
            maximum = max(maximum, absolute(after_interval))
            values = [
                (value + sign * values[j]) / sqrt(2)
                for value, j in zip(values, swapped, strict=True)
            ]
            assert abs(sum(abs(item) ** 2 for item in values) - 1) < ROUNDING
    return maximum, before_reverse


def det_interval(matrix):
    terms = []
    for indexes in permutations(range(3)):
        parity = (-1) ** sum(
            indexes[a] > indexes[b] for a, b in combinations(range(3), 2)
        )
        terms.append(
            scale(
                multiply(
                    matrix[0][indexes[0]],
                    multiply(matrix[1][indexes[1]], matrix[2][indexes[2]]),
                ),
                parity,
            )
        )
    return add(*terms)


def rotation_angle(records, arm):
    assert len(records) == 2
    angles = []
    for lane in records:
        assert len(lane) == 3 and all(len(row) == 3 for row in lane)
        matrix = [[sign_pair(pair)[1] for pair in row] for row in lane]
        for a in range(3):
            for b in range(a, 3):
                dot = add(*(multiply(row[a], row[b]) for row in matrix))
                contains(dot, float(a == b))
        contains(det_interval(matrix), 1.0)
        cosine = scale(difference(add(*(matrix[i][i] for i in range(3))), (1, 1)), 0.5)
        assert cosine[0] <= 1 and cosine[1] >= -1
        angle = acos(min(1.0, cosine[1])), acos(max(-1.0, cosine[0]))
        if arm == "parked":
            contains(angle, 0.0)
            for i, row in enumerate(matrix):
                for j, bounds in enumerate(row):
                    contains(bounds, float(i == j))
        else:
            assert 0 < angle[0] < angle[1] < pi
        angles.append(angle)
    overlaps(*angles)
    return angles


def trig_interval(func, bounds):
    a, b = bounds
    points = [a, b, *(k * pi / 2 for k in range(5) if a <= k * pi / 2 <= b)]
    values = [func(x) for x in points]
    return min(values), max(values)


def accepted_history(history):
    return [i for i, name in enumerate(history) if name[-1] == "arrival"]


def expected_events(events):
    assert set(events) == set(STOPS)
    for stop in STOPS:
        labels = events[stop]
        template = [
            "miss",
            *(f"{n}:{kind}" for n in range(1, 4 * int(stop) + 1) for kind in FAILURES),
            "returned",
        ]
        assert len(labels) == len(template)
        assert labels[0] == "miss" and labels[-1] == "returned"
        assert set(labels) == set(template)


def event_probability(name, stop):
    if name == "returned":
        return 8 ** (-4 * int(stop))
    stage, outcome = name.split(":")
    return 8 ** (1 - int(stage)) / (8 if outcome == "stay" else 4)


def counts_bank(rows, labels, history, read):
    assert len(rows) == len(history)
    all_counts = []
    for tape, event in zip(rows, history, strict=True):
        assert len(tape) == len(labels)
        cells = tuple(total(bin_counts, 3) for bin_counts in tape)
        if event[-1] == "arrival":
            assert cells[0] == 0
        else:
            assert not any(cells[1:])
        assert not any(x for row in tape[:-1] for x in row[1:])
        if not read.startswith("line"):
            assert tape[-1][0] == 0
        all_counts.append(cells)
    assert sum(map(sum, all_counts)) == SHOTS
    return all_counts


def score(rows, indexes):
    plus, minus = (sum(rows[h][-1][j] for h in indexes) for j in (1, 2))
    n = plus + minus
    error = radius(n, width=2)
    point = (plus - minus) / n
    return point, interval(point, error), error, n


def frequency_law(event_rows, labels, history_indexes, stop):
    n_arrived = sum(sum(event_rows[h]) for h in history_indexes)
    assert n_arrived > 0
    max_error = 0.0
    for slot, label in enumerate(labels[1:], start=1):
        count = sum(event_rows[h][slot] for h in history_indexes)
        expected = event_probability(label, stop)
        contains(binomial(count, n_arrived), expected)
        max_error = max(max_error, abs(count / n_arrived - expected))
    returned = sum(event_rows[h][-1] for h in history_indexes)
    return binomial(returned, n_arrived), max_error


def raw_reverse(read, history):
    assert set(read) == {"left", "right"}
    arrived = accepted_history(history)
    bounds = []
    selected = []
    for lane, rows in read.items():
        assert len(rows) == len(history)
        assert sum(total(row, 6) for row in rows) == SHOTS
        allowed = 3 if lane == "left" else 4
        for row, past in zip(rows, history, strict=True):
            if past[-1] == "arrival":
                assert row[0] == 0
            else:
                assert not any(row[1:])
            assert not any(row[j] for j in (2, 3, 4, 5) if j not in (allowed, 5))
        yes = sum(rows[i][allowed] for i in arrived)
        stayed = sum(rows[i][5] for i in arrived)
        before = sum(sum(rows[i]) for i in arrived)
        p = binomial(yes, yes + stayed)
        contains(p, 0.5)
        sample = binomial(yes + stayed, before)
        contains(sample, 1 / 64)
        bounds.append(p)
        selected.append(sample)
    return bounds, selected


def complex_read(record, name, indexes):
    x, y = (score(record[f"{name}_{axis}"], indexes) for axis in ("x", "y"))
    value = complex(x[0], y[0])
    return value, sqrt(x[2] ** 2 + y[2] ** 2), (x[1], y[1]), min(x[3], y[3])


def compare_complex(a, b):
    for left, right in zip(a[2], b[2], strict=True):
        overlaps(left, right)
    return abs(a[0] - b[0]) + a[1] + b[1]


def product_error(a, b):
    return abs(a[0]) * b[1] + abs(b[0]) * a[1] + a[1] * b[1]


def recurrence(line):
    zero, one, two = line
    residual = abs(two[0] * zero[0] - one[0] ** 2)
    upper = product_error(two, zero) + product_error(one, one)
    assert residual <= upper + ROUNDING
    return residual, residual + upper


def forecast(read, angle, stop):
    bounds = scale(angle, int(stop))
    overlaps(read[2][0], trig_interval(cos, bounds))
    overlaps(read[2][1], trig_interval(sin, bounds))


def point_phase(read):
    z, r, _, _ = read
    assert abs(z) > r
    return phase(z), r / sqrt(abs(z) ** 2 - r**2)


def mixture_return(reports, angles, name):
    """Predict the unfiltered second hold from the standing and first holds."""
    cosine = trig_interval(cos, (min(a for a, _ in angles), max(b for _, b in angles)))
    zero, one, two = (reports[stop][name] for stop in STOPS)
    contains(zero[2][1], 0.0)
    factor = scale(add((1.0, 1.0), cosine), 2)
    real = add(zero[2][0], multiply(factor, difference(one[2][0], zero[2][0])))
    imaginary = multiply(scale(cosine, 2), one[2][1])
    overlaps(two[2][0], real)
    overlaps(two[2][1], imaginary)
    predicted = complex(sum(real) / 2, sum(imaginary) / 2)
    return abs(two[0] - predicted)


def verify_view(prepared, events, history, angles, names):
    assert set(prepared) == set(STOPS)
    arrived = accepted_history(history)
    reports = {}
    budget = 0
    for stop in STOPS:
        counts = prepared[stop]
        labels = events[stop]
        assert set(counts) == set(READS)
        bounds = []
        pooled_max = history_max = 0.0
        for read, row in counts.items():
            layout = counts_bank(row, labels, history, read)
            layer, error = frequency_law(layout, labels, arrived, stop)
            bounds.append(layer)
            pooled_max = max(pooled_max, error)
            budget += len(labels)
            for h in arrived:
                _, error = frequency_law(layout, labels, [h], stop)
                history_max = max(history_max, error)
                budget += len(labels)
        record = {
            name: complex_read(counts, name, arrived)
            for name in ("clock", "opposite", "line0", "line1")
        }
        for lane, angle in enumerate(angles):
            forecast(record[f"line{lane}"], angle, stop)
        record["rails"] = {
            axis: score(counts[f"rail_{axis}"], arrived) for axis in ("x", "y", "z")
        }
        if names != "held":
            expected = {"even": (1, 0, 0), "odd": (-1, 0, 0), "quarter": (0, 1, 0)}[
                names
            ]
            for reading, target in zip(record["rails"].values(), expected, strict=True):
                contains(reading[1], target)
        record["returned"] = [min(a for a, _ in bounds), max(b for _, b in bounds)]
        record["max_tape_residual"] = (pooled_max, history_max)
        reports[stop] = record
        budget += len(READS)
    for stop in ("1", "2"):
        for axis in ("x", "y", "z"):
            overlaps(reports[stop]["rails"][axis][1], reports["0"]["rails"][axis][1])
    residuals = [
        recurrence([reports[t][f"line{lane}"] for t in STOPS]) for lane in range(2)
    ]
    reports["recurrence"] = residuals
    reports["mixture_residual"] = {
        name: mixture_return(reports, angles, name) for name in ("clock", "opposite")
    }
    return reports, budget


def verify_launch(launch, events, history, angles):
    assert set(launch) == {"raw_reverse", "arms"}
    assert set(launch["arms"]) == set(ARMS)
    budget = 16
    reverse, raw_success = raw_reverse(launch["raw_reverse"], history)
    readings = {}
    for arm, preparations in launch["arms"].items():
        assert set(preparations) == set(PREPARATIONS)
        views = {}
        for name, body in preparations.items():
            view, cost = verify_view(body, events, history, angles[arm], name)
            views[name] = view
            budget += cost
        readings[arm] = views
    report = {
        "raw_reverse": reverse,
        "raw_reverse_success": raw_success,
        "max_flat_return_error": 0.0,
        "minimum_active_vs_parked": 2.0,
        "max_line_phase_error": 0.0,
        "max_recurrence_residual": [0.0, 0.0],
        "min_clock_counts": SHOTS,
        "max_rail_point_drift": 0.0,
    }
    for arm, views in readings.items():
        for stop in STOPS:
            for left, right in combinations(("even", "odd", "quarter"), 2):
                report["max_flat_return_error"] = max(
                    report["max_flat_return_error"],
                    compare_complex(
                        views[left][stop]["clock"], views[right][stop]["clock"]
                    ),
                )
        for view in views.values():
            for stop in STOPS:
                for lane in range(2):
                    line = view[stop][f"line{lane}"]
                    report["min_clock_counts"] = min(
                        report["min_clock_counts"], line[3]
                    )
                    if arm == "active" and stop != "0":
                        measured, radius_phase = point_phase(line)
                        assert (
                            measured - radius_phase > 0 and measured + radius_phase < pi
                        )
                        mid = sum(angles[arm][lane]) * int(stop) / 2
                        report["max_line_phase_error"] = max(
                            report["max_line_phase_error"], abs(measured - mid)
                        )
                for axis, read in view[stop]["rails"].items():
                    origin = view["0"]["rails"][axis][0]
                    report["max_rail_point_drift"] = max(
                        report["max_rail_point_drift"], abs(read[0] - origin)
                    )
            report["max_recurrence_residual"] = [
                max(x, y)
                for x, y in zip(
                    report["max_recurrence_residual"],
                    map(max, zip(*view["recurrence"], strict=True)),
                    strict=True,
                )
            ]
    for stop in ("1", "2"):
        view = [readings[arm]["held"][stop]["clock"] for arm in ARMS]
        separation = max(
            lower_abs(difference(a, b))
            for a, b in zip(view[0][2], view[1][2], strict=True)
        )
        assert separation > 0
        report["minimum_active_vs_parked"] = min(
            report["minimum_active_vs_parked"], separation
        )
    report["readings"] = readings
    return report, budget


def extrema(parts):
    parts = list(parts)
    return [min(a for a, _ in parts), max(b for _, b in parts)]


def summarize(donor, readings, angles, clear_upper):
    views = [
        view
        for report in readings
        for arm in report["readings"].values()
        for view in arm.values()
    ]
    return {
        "source": donor["source"],
        "paths": donor["paths"],
        "active_period_angle_interval": extrema(angles),
        "independent_clear_residual_upper": clear_upper,
        "matched_return_by_stop": {
            stop: extrema(view[stop]["returned"] for view in views) for stop in STOPS
        },
        "raw_reverse_flip_probability": extrema(
            p for r in readings for p in r["raw_reverse"]
        ),
        "raw_reverse_prior_admission": extrema(
            p for r in readings for p in r["raw_reverse_success"]
        ),
        "max_tape_point_error_pooled_and_per_history": [
            max(view[stop]["max_tape_residual"][i] for view in views for stop in STOPS)
            for i in (0, 1)
        ],
        "max_line_recurrence_point_and_upper": list(
            map(
                max, zip(*(r["max_recurrence_residual"] for r in readings), strict=True)
            )
        ),
        "max_full_clock_second_hold_forecast_residual": {
            name: max(view["mixture_residual"][name] for view in views)
            for name in ("clock", "opposite")
        },
        "min_terminal_line_clicks": min(r["min_clock_counts"] for r in readings),
        "max_active_line_phase_point_error": max(
            r["max_line_phase_error"] for r in readings
        ),
        "min_held_active_vs_parked_clock_difference": min(
            r["minimum_active_vs_parked"] for r in readings
        ),
        "max_same_return_across_equal_weight_phases_upper": max(
            r["max_flat_return_error"] for r in readings
        ),
        "max_rail_point_drift": max(r["max_rail_point_drift"] for r in readings),
    }


def read():
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    data = json.loads(raw)
    assert (data["shots"], data["family"]) == (SHOTS, FAMILY)
    assert data["seeds"] == [226531, 226547]
    assert data["design_sha256"] == sha((HERE / "DESIGN.md").read_bytes())
    prior = gzip.decompress(
        (HERE.parent / "parallel_native_band/records.json.gz").read_bytes()
    )
    assert data["prior_sha256"] == sha(prior)
    old = {tuple(row["source"]): row for row in json.loads(prior)["donors"]}
    assert len(data["donors"]) == len(old) == 2
    assert {tuple(row["source"]) for row in data["donors"]} == set(old)
    report = []
    budget = 0
    for donor in data["donors"]:
        previous = old[tuple(donor["source"])]
        for key in ("paths", "history"):
            assert donor[key] == previous[key]
        events = donor["events"]
        expected_events(events)
        assert len(donor["stations"]) == 2
        readings = []
        station_angles = []
        clear_upper = 0.0
        for station in donor["stations"]:
            assert (
                set(station["calibrations"]) == set(station["rotations"]) == set(ARMS)
            )
            angles = {}
            for arm in ARMS:
                clear, _ = clear_calibration(
                    station["calibrations"][arm], -1 if arm == "active" else 1
                )
                clear_upper = max(clear_upper, clear)
                angles[arm] = rotation_angle(station["rotations"][arm], arm)
                budget += 50
            station_angles.extend(angles["active"])
            assert len(station["launches"]) == 2
            for launch in station["launches"]:
                result, cost = verify_launch(launch, events, donor["history"], angles)
                readings.append(result)
                budget += cost
        report.append(summarize(donor, readings, station_angles, clear_upper))
    assert budget <= FAMILY
    return {"donors": report, "checked_scalar_budget": budget, "family": FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
