"""Independently read the parallel native hand-off receipt with the standard library."""

import gzip
from hashlib import sha256
from itertools import pairwise, product
import json
from math import log, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHOTS = 2**26
FAMILY = 2**25
AXES = ("X", "Y", "Z")
STOPS = ("input", "one", "two")
PREPARATIONS = (*(axis + sign for axis in AXES for sign in ("+", "-")), "held")
SIGNS = tuple(a + b for a, b in product("+-", repeat=2))
PATHS = {
    ("12", 4194413, 0): ((1, 8, 3), (5, 11, 10)),
    ("13", 16777454, 9): ((0, 10, 6), (1, 9, 3)),
}
ROUNDING = 2e-12


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def sha(raw):
    return sha256(raw).hexdigest()


def total(row, width):
    assert len(row) == width
    assert all(type(value) is int and value >= 0 for value in row)
    return sum(row)


def radius(count, width=1):
    assert count > 0
    return width * sqrt(log(2 * FAMILY / 0.01) / (2 * count)) + ROUNDING


def interval(point, error):
    return point - error, point + error


def intersects(a, b):
    assert max(a[0], b[0]) <= min(a[1], b[1]) + ROUNDING


def contains(a, value):
    intersects(a, (value, value))


def absolute(a):
    return max(map(abs, a))


def lower_abs(a):
    return 0.0 if a[0] <= 0 <= a[1] else min(map(abs, a))


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def event_probability(label):
    return 1 / 8 if label.startswith("first_") else 1 / 64


def arrived_event(label, stop):
    return (
        stop == "input"
        and label != "miss"
        or label.startswith(f"{'first' if stop == 'one' else 'second'}_move:")
    )


def validate_events(events):
    one = {f"first_{result}:{s}" for s in SIGNS for result in ("stay", "move")}
    two = {f"first_stay:{s}" for s in SIGNS} | {
        f"second_{result}:{s}:{t}"
        for s in SIGNS
        for t in SIGNS
        for result in ("stay", "move")
    }
    assert set(events) in ({"one", "two"}, set(STOPS))
    for stop, expected in (("one", one), ("two", two)):
        labels = events[stop]
        assert len(labels) == len(expected) + 1 and labels[0] == "miss"
        assert set(labels[1:]) == expected
    if "input" in events:
        assert events["input"] == ["miss", "used"]
    return {"input": ["miss", "used"], **events}


def parse_bank(bank, labels, history, stop, *, copied=False):
    assert len(bank) == len(history)
    event_rows = []
    for tape, past in zip(bank, history, strict=True):
        assert len(tape) == len(labels)
        event_rows.append(tuple(total(row, 5) for row in tape))
        for label, row in zip(labels, tape, strict=True):
            if label == "miss" or not arrived_event(label, stop):
                assert not any(row[1:])
            else:
                assert row[0] == 0
                if not copied:
                    assert not any(row[3:])
        # Numbers may be zero in a rare realized history, but the categories
        # of a legitimate gateway failure cannot be changed after the fact.
        if past[-1] == "arrival":
            assert tape[0][0] == 0
        else:
            assert not any(event_rows[-1][1:])
    assert sum(map(sum, event_rows)) == SHOTS
    return event_rows


def arrivals(history):
    return [i for i, tape in enumerate(history) if tape[-1] == "arrival"]


def score(bank, history_indexes, event_indexes, bins=(1, 2)):
    plus, minus = (
        sum(bank[h][e][which] for h in history_indexes for e in event_indexes)
        for which in bins
    )
    used = plus + minus
    error = radius(used, width=2)
    point = (plus - minus) / used
    return point, interval(point, error)


def scalar_tape(event_rows, labels, history_indexes):
    combined = zip(*(event_rows[i] for i in history_indexes), strict=True)
    counts = tuple(map(sum, combined))
    kept = sum(counts[1:])
    assert kept > 0 and counts[0] == 0
    error = radius(kept)
    point_error = 0.0
    for label, count in zip(labels[1:], counts[1:], strict=True):
        expected = event_probability(label)
        point = count / kept
        contains(interval(point, error), expected)
        point_error = max(point_error, abs(point - expected))
    return counts, kept, point_error


def check_prefixes(counts, labels, stop):
    """Read the adjacent sign probabilities on their own prefix denominators."""
    indexed = dict(zip(labels, counts, strict=True))
    n = sum(counts)
    error = 0.0
    checks = 0

    def compare(marked, all_starts, value):
        nonlocal error, checks
        point = marked / all_starts
        contains(interval(point, radius(all_starts)), value)
        error = max(error, abs(point - value))
        checks += 1

    for first in SIGNS:
        refused = indexed[f"first_stay:{first}"]
        if stop == "one":
            moved = indexed[f"first_move:{first}"]
        else:
            followups = [
                (
                    indexed[f"second_stay:{first}:{later}"],
                    indexed[f"second_move:{first}:{later}"],
                )
                for later in SIGNS
            ]
            moved = sum(a + b for a, b in followups)
            for stayed, last in followups:
                compare(stayed + last, moved, 1 / 4)
                compare(last, stayed + last, 1 / 2)
        compare(refused + moved, n, 1 / 4)
        compare(moved, refused + moved, 1 / 2)
    return error, checks


def check_tape_width(tapes):
    """One frequency comparison for each pre-existing history and tape category."""
    largest = max(
        (max(values) - min(values)) / SHOTS
        for all_h in zip(*tapes, strict=True)
        for values in zip(*all_h, strict=True)
    )
    width = 2 * radius(SHOTS)
    assert largest <= width
    return largest, largest + width


def moved_bounds(event_rows, labels, history_indexes, stop):
    selected = [i for i, label in enumerate(labels) if arrived_event(label, stop)]
    all_arrivals = sum(sum(event_rows[h][1:]) for h in history_indexes)
    moved = sum(event_rows[h][i] for h in history_indexes for i in selected)
    bounds = interval(moved / all_arrivals, radius(all_arrivals))
    contains(bounds, 0.5 if stop == "one" else 0.25)
    return bounds


def check_rod(record):
    assert set(record) == {"ports", "epochs", "cut", "key_by_reply", "out_and_back"}
    assert record["epochs"] == [0, 1, 2]
    assert type(record["cut"]) is bool
    available = 32
    for leg, trace in enumerate(record["out_and_back"]):
        assert len(trace) == 1
        step = trace[0]
        assert step["from_to"] == [leg, 1 - leg]
        banks = step["erasures_and_receipts_by_bit"]
        assert len(banks) == 2
        assert sum(total(row, 2) for row in banks) == available
        hist = step["cross_minus_counts_on_bright_rail"]
        assert total(hist, 13) == available
        assert hist[0] == sum(row[0] for row in banks)
        received = sum(row[1] for row in banks)
        assert available - hist[0] == received
        available = received
    a, b = record["key_by_reply"]
    assert total(a, 3) + total(b, 3) == 32
    assert a[1] == b[0] == 0 and a[0] + b[1] == available
    assert a[2] + b[2] == 32 - available
    assert (available == 0) if record["cut"] else (available > 0)
    return available


def ranging(rows, paths):
    if rows and isinstance(rows[0], list):
        rows = [item for edge_records in rows for item in edge_records]
    expected = {
        (pair, cut)
        for path in paths
        for edge in pairwise(path)
        for pair in (tuple(edge), tuple(reversed(edge)))
        for cut in (False, True)
    }
    actual = {(tuple(row["ports"]), row["cut"]) for row in rows}
    assert actual == expected and len(rows) == len(expected)
    return sum(check_rod(row) for row in rows)


def references(rows):
    checked = {}
    maximum = 0.0
    budget = 0
    for row in rows:
        stage, lane, sign = (row[key] for key in ("stage", "lane", "prior_sign"))
        assert (stage, lane, sign) not in checked
        assert len(row["before"]) == len(row["after"]) == stage
        before = []
        for original, oriented in zip(row["before"], row["after"], strict=True):
            for pair in (original, oriented):
                assert total(pair, 2) == SHOTS
            error = radius(SHOTS, width=2)
            before.append(interval((original[0] - original[1]) / SHOTS, error))
            after = interval((oriented[0] - oriented[1]) / SHOTS, error)
            contains(after, 0.0)
            maximum = max(maximum, absolute(after))
            budget += 2
        checked[stage, lane, sign] = before
    assert set(checked) == {
        (stage, lane, sign)
        for stage, signs in ((1, (None,)), (2, ("+", "-")))
        for lane in (0, 1)
        for sign in signs
    }
    return checked, maximum, budget


def compare_preparation(trajectory, basis, label, selection, history, index, stop, out):
    observed_point, observed = score(trajectory[stop][basis], history, selection)
    expected_point, expected = score(trajectory["input"][basis], history, [1])
    intersects(observed, expected)
    if label != "held":
        reference = int(label[0] == basis) * (1 if label[1] == "+" else -1)
        contains(observed, reference)
        contains(expected, reference)
        if index is None and reference:
            out["minimum_calibration_strength"] = min(
                out["minimum_calibration_strength"], lower_abs(observed)
            )
    else:
        delta = abs(observed_point - expected_point)
        if index is None:
            out["held_max_pooled_drift"] = max(out["held_max_pooled_drift"], delta)
            out["held"][stop][basis] = observed
        else:
            out["held_max_resolved_tape_drift"] = max(
                out["held_max_resolved_tape_drift"], delta
            )


def verify_launch(launch, events, history, precal):
    assert set(launch) == {"settings", "copied", "unoriented"}
    assert set(launch["settings"]) == set(PREPARATIONS)
    assert set(launch["copied"]) == {"X", "Y"}
    assert set(launch["unoriented"]) == {"Z+", "Z-"}
    arrived = arrivals(history)
    shapes = {stop: [] for stop in STOPS}
    result = {
        "maximum_scalar_tape_residual_per_history": 0.0,
        "maximum_scalar_tape_residual_pooled": 0.0,
        "minimum_calibration_strength": 1.0,
        "held_max_pooled_drift": 0.0,
        "held_max_resolved_tape_drift": 0.0,
        "held": {stop: {} for stop in STOPS},
        "moved": {"one": [], "two": []},
        "copy_max_signed_abs": 0.0,
        "copy_pooled_signed_abs": 0.0,
        "copy_by_history_signed_abs": 0.0,
        "prefix_max_residual": 0.0,
    }
    budget = 0
    for label, trajectory in launch["settings"].items():
        assert set(trajectory) == set(STOPS)
        for stop in STOPS:
            assert set(trajectory[stop]) == set(AXES)
            labels = events[stop]
            selected = [i for i, name in enumerate(labels) if arrived_event(name, stop)]
            for axis, bank in trajectory[stop].items():
                rows = parse_bank(bank, labels, history, stop)
                shapes[stop].append(rows)
                budget += len(history) * len(labels) * 5
                if stop == "input":
                    _, read = score(bank, arrived, selected)
                    if label == "held":
                        result["held"]["input"][axis] = read
                    else:
                        expected = int(label[0] == axis) * (
                            1 if label[1] == "+" else -1
                        )
                        contains(read, expected)
                    budget += 1
                    continue
                observed, _, residual = scalar_tape(rows, labels, arrived)
                budget += len(labels)
                prefix_residual, checks = check_prefixes(observed, labels, stop)
                result["prefix_max_residual"] = max(
                    result["prefix_max_residual"], prefix_residual
                )
                budget += checks
                result["maximum_scalar_tape_residual_pooled"] = max(
                    result["maximum_scalar_tape_residual_pooled"], residual
                )
                for h in arrived:
                    _, _, residual = scalar_tape(rows, labels, [h])
                    result["maximum_scalar_tape_residual_per_history"] = max(
                        result["maximum_scalar_tape_residual_per_history"], residual
                    )
                    budget += len(labels)
                result["moved"][stop].append(moved_bounds(rows, labels, arrived, stop))
                budget += 1
                compare_preparation(
                    trajectory, axis, label, selected, arrived, None, stop, result
                )
                budget += 2
                for e in selected:
                    compare_preparation(
                        trajectory, axis, label, [e], arrived, e, stop, result
                    )
                    budget += 2
    result["tape_difference"] = {
        stop: check_tape_width(rows) for stop, rows in shapes.items()
    }

    for bank in launch["copied"].values():
        labels = events["two"]
        parse_bank(bank, labels, history, "two", copied=True)
        budget += len(history) * len(labels) * 5
        selected = [i for i, name in enumerate(labels) if arrived_event(name, "two")]
        for index, mask in enumerate((selected, *([i] for i in selected))):
            for bins in ((1, 2), (3, 4)):
                _, reading = score(bank, arrived, mask, bins)
                contains(reading, 0.0)
                result["copy_max_signed_abs"] = max(
                    result["copy_max_signed_abs"], absolute(reading)
                )
                if index == 0:
                    result["copy_pooled_signed_abs"] = max(
                        result["copy_pooled_signed_abs"], absolute(reading)
                    )
                budget += 1
        for h, e, bins in product(arrived, selected, ((1, 2), (3, 4))):
            _, reading = score(bank, [h], [e], bins)
            contains(reading, 0.0)
            result["copy_by_history_signed_abs"] = max(
                result["copy_by_history_signed_abs"], absolute(reading)
            )
            budget += 1

    unoriented = {}
    for label, bank in launch["unoriented"].items():
        labels = events["one"]
        rows = parse_bank(bank, labels, history, "one")
        budget += len(history) * len(labels) * 5
        _, locations = score(
            bank,
            arrived,
            [i for i, name in enumerate(labels) if arrived_event(name, "one")],
        )
        contains(locations, 1 if label == "Z+" else -1)
        vacant = 1 if label == "Z+" else 0
        held_overlap = precal[1, vacant, None][0]
        # The clear reference reader reports the squared overlap itself.
        d = max(0.0, held_overlap[0]), min(1.0, held_overlap[1])
        by_word = {}
        far = sum(sum(rows[h][1:]) for h in arrived)
        for word in SIGNS:
            indexes = [i for i, name in enumerate(labels) if name.endswith(f":{word}")]
            seen = sum(rows[h][i] for h in arrived for i in indexes)
            p = interval(seen / far, radius(far))
            sign = 1 if word[vacant] == "+" else -1
            expected = tuple(sorted((1 + sign * value) / 4 for value in d))
            intersects(p, expected)
            by_word[word] = p
        unoriented[label] = by_word
        budget += 1 + len(SIGNS)
    result["unoriented_tape_separation"] = max(
        lower_abs(difference(unoriented["Z+"][word], unoriented["Z-"][word]))
        for word in SIGNS
    )
    assert result["unoriented_tape_separation"] > 0
    return result, budget


def summarize(donor, rows, overlaps, received):
    def value(which):
        return max(row[which] for row in rows)

    return {
        "source": donor["source"],
        "paths": donor["paths"],
        "keyed_returns": received,
        "largest_oriented_clear_overlap": overlaps,
        "max_scalar_tape_residual_pooled": value("maximum_scalar_tape_residual_pooled"),
        "max_scalar_tape_residual_by_history": value(
            "maximum_scalar_tape_residual_per_history"
        ),
        "max_prefix_residual": value("prefix_max_residual"),
        "max_tape_diff_original_starts": {
            stop: list(
                map(
                    max,
                    zip(*(row["tape_difference"][stop] for row in rows), strict=True),
                )
            )
            for stop in STOPS
        },
        "minimum_prepared_axis_strength": min(
            row["minimum_calibration_strength"] for row in rows
        ),
        "held_comparisons": {
            stop: {
                axis: [
                    min(row["held"][stop][axis][0] for row in rows),
                    max(row["held"][stop][axis][1] for row in rows),
                ]
                for axis in AXES
            }
            for stop in STOPS
        },
        "held_max_pooled_drift": value("held_max_pooled_drift"),
        "held_max_resolved_tape_drift": value("held_max_resolved_tape_drift"),
        "moved_given_gateway_arrival": {
            stop: [
                min(a for row in rows for a, _ in row["moved"][stop]),
                max(b for row in rows for _, b in row["moved"][stop]),
            ]
            for stop in ("one", "two")
        },
        "max_copied_lane_signed_upper": value("copy_max_signed_abs"),
        "max_copied_lane_pooled_signed_upper": value("copy_pooled_signed_abs"),
        "max_copied_lane_by_history_signed_upper": value("copy_by_history_signed_abs"),
        "minimum_unoriented_tape_separation": min(
            row["unoriented_tape_separation"] for row in rows
        ),
    }


def read():
    data = unpack(HERE / "records.json.gz")
    assert (data["shots"], data["family"]) == (SHOTS, FAMILY)
    assert data["seeds"] == [226421, 226433]
    assert data["design_sha256"] == sha((HERE / "DESIGN.md").read_bytes())
    optical_raw = gzip.decompress(
        (HERE.parent / "gateway_optical/records.json.gz").read_bytes()
    )
    assert data["optical_sha256"] == sha(optical_raw)
    optical_data = json.loads(optical_raw)
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == optical_data[key]
    optical = {tuple(row["source"]): row for row in optical_data["donors"]}
    assert len(data["donors"]) == len(PATHS) == 2
    assert (
        {tuple(row["source"]) for row in data["donors"]} == set(optical) == set(PATHS)
    )
    budget = 0
    report = []
    for donor in data["donors"]:
        tag = tuple(donor["source"])
        paths = tuple(map(tuple, donor["paths"]))
        assert paths == PATHS[tag]
        assert donor["history"] == optical[tag]["history"]
        events = validate_events(donor["events"])
        assert len(donor["stations"]) == 2
        records = []
        max_overlap = 0.0
        received = 0
        for station in donor["stations"]:
            received += ranging(station["ranging"], paths)
            precal, upper, cost = references(station["references"])
            budget += cost
            max_overlap = max(max_overlap, upper)
            assert len(station["launches"]) == 2
            for launch in station["launches"]:
                result, cost = verify_launch(launch, events, donor["history"], precal)
                budget += cost
                records.append(result)
        report.append(summarize(donor, records, max_overlap, received))
    assert budget <= FAMILY
    return {"donors": report, "checked_scalar_budget": budget, "family": FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
