"""Decode native recoil responses directly from independent detector banks."""

from itertools import product
import gzip
from hashlib import sha256
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SHOTS = 2**28
FAMILY = 2**21
MOMENTA = ("near", "far")
SETTINGS = (
    "zero",
    *(f"{where}_{sign}" for where in MOMENTA for sign in ("positive", "negative")),
)
READS = ("Z", "X01", "Y01", "X02", "Y02", "X12", "Y12")
WEIGHTS = {
    "incoming": (0, 1),
    "local": (0, 1, 1, -1, -1),
    "forward": (0, 0, 0, 0, 1, 0, 1, 0, -1, 0, -1),
    "copied": (0, 1, 1, -1, -1, 1, 1, -1, -1),
    "onward": (0, 1, 1, 1, -1, -1, -1),
}
ROUNDING = 2e-12


def sha(raw):
    return sha256(raw).hexdigest()


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def radius(n, width=1):
    assert n > 0
    return width * sqrt(log(2 * FAMILY / 0.01) / (2 * n)) + ROUNDING


def counts_total(row, size):
    assert len(row) == size
    assert all(type(value) is int and value >= 0 for value in row)
    return sum(row)


def interval(point, error):
    return point - error, point + error


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def scale(a, value):
    return tuple(sorted(x * value for x in a))


def average(a, b):
    return (a[0] + b[0]) / 2, (a[1] + b[1]) / 2


def multiply(a, b):
    corners = [x * y for x, y in product(a, b)]
    return min(corners), max(corners)


def overlaps(a, b):
    assert max(a[0], b[0]) <= min(a[1], b[1]) + ROUNDING


def includes(a, value):
    overlaps(a, (value, value))


def upper_abs(bounds):
    return max(map(abs, bounds))


def lower_abs(bounds):
    if bounds[0] <= 0 <= bounds[1]:
        return 0.0
    return min(map(abs, bounds))


def pure_plate(bank):
    assert len(bank) == 2
    output = []
    for row in bank:
        assert counts_total(row, 2) == SHOTS
        output.append(interval((row[0] - row[1]) / SHOTS, radius(SHOTS, width=2)))
    return output


def plate_reads(plates, kicks):
    assert set(plates) == set(SETTINGS)
    base = pure_plate(plates["zero"])
    includes(base[0], 1.0)
    includes(base[1], 0.0)
    results = {}
    for length, angle in kicks.items():
        plus = pure_plate(plates[f"{length}_positive"])
        minus = pure_plate(plates[f"{length}_negative"])
        for data, handedness in ((plus, 1), (minus, -1)):
            includes(data[0], cos(angle))
            includes(data[1], handedness * sin(angle))
        sine = scale(difference(plus[1], minus[1]), 0.5)
        cosine = average(plus[0], minus[0])
        assert sine[0] > 0 and cosine[0] > 0
        results[length] = sine, cosine
    return results


def checked_bank(bank, history, arm):
    total = 0
    assert len(bank) == len(history)
    for tape, event in zip(bank, history, strict=True):
        assert len(tape) == len(WEIGHTS[arm])
        total += sum(counts_total(row, 3) for row in tape)
        assert not any(tape[0][1:])
        if event[-1] == "arrival":
            assert tape[0][0] == 0
        else:
            assert not any(value for row in tape[1:] for value in row)
    assert total == SHOTS


def aggregate_rows(bank, members, arm):
    events = len(WEIGHTS[arm])
    sums = [
        [sum(bank[h][j][i] for h in members) for i in range(3)]
        for j in range(1, events)
    ]
    far = sum(map(sum, sums))
    assert far > 0
    return sums, far


def signed(bank, members, arm):
    rows, far = aggregate_rows(bank, members, arm)
    weights = WEIGHTS[arm][1:]
    point = (
        sum(
            weight * (row[0] - row[1])
            for weight, row in zip(weights, rows, strict=True)
        )
        / far
    )
    return point, radius(far, width=2)


def probability(bank, members, arm, outcome=None):
    rows, far = aggregate_rows(bank, members, arm)
    if outcome is None:
        successes = sum(map(sum, rows[:2]))
    else:
        successes = sum(row[outcome] for row in rows)
    return interval(successes / far, radius(far))


def coordinate_max(banks):
    """Compare corresponding original-start bins across independently read settings."""
    bins = (zip(*tape, strict=True) for tape in zip(*banks, strict=True))
    largest = 0
    for tape in bins:
        for event in tape:
            for cell in zip(*event, strict=True):
                largest = max(largest, max(cell) - min(cell))
    point = largest / SHOTS
    error = 2 * radius(SHOTS)
    assert point <= error
    return point, point + error


def pooled_kick_difference(plus, minus, members, arm):
    pos, pos_error = signed(plus, members, arm)
    neg, neg_error = signed(minus, members, arm)
    return interval(pos - neg, pos_error + neg_error)


def condition_members(history):
    arrivals = [i for i, event in enumerate(history) if event[-1] == "arrival"]
    assert arrivals
    return {
        "pooled": arrivals,
        "gateway_plus": [i for i in arrivals if history[i][1] == "+"],
        "gateway_minus": [i for i in arrivals if history[i][1] == "-"],
    }


def verify_structure(launch, history):
    assert set(launch["incoming"]) == {"plain", "rotated"}
    assert set(launch["settings"]) == set(SETTINGS)
    budget = 0
    for mark in launch["incoming"].values():
        assert set(mark) == set(READS)
        for bank in mark.values():
            checked_bank(bank, history, "incoming")
            budget += len(history) * len(WEIGHTS["incoming"]) * 3
    for setting in launch["settings"].values():
        assert set(setting) == set(WEIGHTS) - {"incoming"}
        for arm, view in setting.items():
            assert set(view) == set(READS)
            for bank in view.values():
                checked_bank(bank, history, arm)
                budget += len(history) * len(WEIGHTS[arm]) * 3
    return budget


def verify_launch(launch, history, plates):
    budget = verify_structure(launch, history)
    incoming = launch["incoming"]
    settings = launch["settings"]
    coordinates = condition_members(history)
    result = {
        "raw_controls": {},
        "resolved": {"local": 0, "forward": 0},
        "strongest_resolved": {"local": {}, "forward": {}},
        "max_forecast_residual": {"local": 0.0, "forward": 0.0},
        "max_null_upper": {"copied": 0.0, "onward": 0.0},
        "sign_losses": {"near": [], "far": []},
        "far_over_near": [],
    }
    for arm in ("copied", "onward"):
        result["raw_controls"][arm] = [
            coordinate_max([settings[label][arm][read] for label in SETTINGS])
            for read in READS
        ]
    for group, (sine, cosine) in plates.items():
        arm_plus = settings[f"{group}_positive"]
        arm_minus = settings[f"{group}_negative"]
        for arm in ("local", "forward"):
            result["raw_controls"].setdefault(f"{arm}_Z", []).append(
                coordinate_max([arm_plus[arm]["Z"], arm_minus[arm]["Z"]])
            )
        for label, members in coordinates.items():
            for rung in range(3):
                overlaps(
                    probability(incoming["plain"]["Z"], members, "incoming", rung),
                    probability(incoming["rotated"]["Z"], members, "incoming", rung),
                )
                budget += 2
            p0 = probability(settings["zero"]["local"]["Z"], members, "local")
            predicted = scale(
                multiply(difference(scale(p0, 2), (1, 1)), difference((1, 1), cosine)),
                0.5,
            )
            assert predicted[0] > 0
            for kicked in (arm_plus, arm_minus):
                p_kicked = probability(kicked["local"]["Z"], members, "local")
                drop = difference(p0, p_kicked)
                assert drop[0] > 0
                overlaps(drop, predicted)
                result["sign_losses"][group].append(drop)
                budget += 2
            for read in READS[1:]:
                x_plain, d_plain = signed(incoming["plain"][read], members, "incoming")
                x_rotated, d_rotated = signed(
                    incoming["rotated"][read], members, "incoming"
                )
                forecast = multiply(
                    sine, interval(x_plain - x_rotated, d_plain + d_rotated)
                )
                budget += 2
                observed_arms = {}
                for arm, factor in (
                    ("local", 1),
                    ("forward", 0.25),
                    ("copied", 0),
                    ("onward", 0),
                ):
                    expected = scale(forecast, factor)
                    observed = pooled_kick_difference(
                        arm_plus[arm][read], arm_minus[arm][read], members, arm
                    )
                    observed_arms[arm] = observed
                    overlaps(expected, observed)
                    budget += 2
                    if not factor:
                        result["max_null_upper"][arm] = max(
                            result["max_null_upper"][arm], upper_abs(observed)
                        )
                        continue
                    result["max_forecast_residual"][arm] = max(
                        result["max_forecast_residual"][arm],
                        abs(sum(expected) - sum(observed)) / 2,
                    )
                    resolved = min(lower_abs(expected), lower_abs(observed))
                    if resolved:
                        result["resolved"][arm] += 1
                        current = result["strongest_resolved"][arm]
                        if resolved > current.get("lower_abs", 0):
                            result["strongest_resolved"][arm] = {
                                "lower_abs": resolved,
                                "kick": group,
                                "history_group": label,
                                "reader": read,
                                "observed": observed,
                                "predicted": expected,
                            }
                overlaps(observed_arms["forward"], scale(observed_arms["local"], 0.25))
    for members in coordinates.values():
        for sign in ("positive", "negative"):
            near = probability(settings[f"near_{sign}"]["local"]["Z"], members, "local")
            far = probability(settings[f"far_{sign}"]["local"]["Z"], members, "local")
            drop = difference(near, far)
            assert drop[0] > 0
            result["far_over_near"].append(drop)
    return result, budget


def inherited_choices(donor, optical, continuation):
    tag = tuple(donor["source"])
    old = optical[tag]
    assert donor["history"] == old["history"] == continuation[tag]["history"]
    assert donor["seam"] == old["seam"] == continuation[tag]["exit_seam"]
    assert donor["onward_seam"] == continuation[tag]["onward_seam"]
    frequency_unit = 2 * pi / 2**20
    for group, arm in (("near", "upper"), ("far", "lower")):
        winding = min(
            launch["moving"][1]["lines"][arm]["material_wavelength"]["winding"]
            for station in old["stations"]
            for launch in station
        )
        assert winding > 0
        assert abs(donor["kicks"][group] - winding * frequency_unit) <= ROUNDING


def summarize(donor, records):
    summary = {
        "source": donor["source"],
        "seam": donor["seam"],
        "onward_seam": donor["onward_seam"],
        "kicks": donor["kicks"],
    }
    summary["resolved_comparisons"] = {
        arm: sum(row["resolved"][arm] for row in records)
        for arm in ("local", "forward")
    }
    summary["strongest_resolved"] = {
        arm: max(
            (r["strongest_resolved"][arm] for r in records),
            key=lambda reading: reading.get("lower_abs", 0),
        )
        for arm in ("local", "forward")
    }
    summary["max_forecast_residual"] = {
        arm: max(row["max_forecast_residual"][arm] for row in records)
        for arm in ("local", "forward")
    }
    summary["max_null_odd_upper"] = {
        arm: max(row["max_null_upper"][arm] for row in records)
        for arm in ("copied", "onward")
    }
    summary["max_full_bin_differences_point_and_upper"] = {
        arm: list(
            map(
                max,
                zip(
                    *(part for row in records for part in row["raw_controls"][arm]),
                    strict=True,
                ),
            )
        )
        for arm in ("copied", "onward", "local_Z", "forward_Z")
    }
    summary["first_plus_probability_drop_bounds"] = {}
    for group in MOMENTA:
        losses = [bounds for row in records for bounds in row["sign_losses"][group]]
        summary["first_plus_probability_drop_bounds"][group] = [
            min(a for a, _ in losses),
            max(b for _, b in losses),
        ]
    losses = [bounds for row in records for bounds in row["far_over_near"]]
    summary["first_plus_far_over_near_drop_bounds"] = [
        min(a for a, _ in losses),
        max(b for _, b in losses),
    ]
    return summary


def read():
    data = unpack(HERE / "records.json.gz")
    assert (data["shots"], data["family"]) == (SHOTS, FAMILY)
    assert data["seeds"] == [226307, 226313]
    assert data["design_sha256"] == sha((HERE / "DESIGN.md").read_bytes())
    optical_path = HERE.parent / "gateway_optical/records.json.gz"
    continuation_path = HERE.parent / "gateway_exit_continuation/records.json.gz"
    optical_raw = gzip.decompress(optical_path.read_bytes())
    assert data["optical_sha256"] == sha(optical_raw)
    optical_data = json.loads(optical_raw)
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == optical_data[key]
    optical = {tuple(row["source"]): row for row in optical_data["donors"]}
    continuation = {
        tuple(row["source"]): row for row in unpack(continuation_path)["donors"]
    }
    assert len(data["donors"]) == len(optical) == 2
    assert {tuple(row["source"]) for row in data["donors"]} == set(optical)
    summaries = []
    budget = 0
    for donor in data["donors"]:
        inherited_choices(donor, optical, continuation)
        assert set(donor["kicks"]) == set(MOMENTA)
        assert 0 < donor["kicks"]["near"] < donor["kicks"]["far"] < pi / 2
        assert len(donor["stations"]) == 2
        report = []
        for station in donor["stations"]:
            plates = plate_reads(station["plates"], donor["kicks"])
            budget += 2 * len(SETTINGS)
            assert len(station["launches"]) == 2
            station_rows = []
            for launch in station["launches"]:
                result, cost = verify_launch(launch, donor["history"], plates)
                station_rows.append(result)
                budget += cost
            assert all(
                any(row["resolved"][arm] for row in station_rows)
                for arm in ("local", "forward")
            )
            report.extend(station_rows)
        summaries.append(summarize(donor, report))
    assert budget <= FAMILY
    return {"donors": summaries, "checked_scalar_budget": budget, "family": FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
