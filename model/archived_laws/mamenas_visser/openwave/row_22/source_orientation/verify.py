"""Decode the archived receiver records with only the Python standard library."""

import argparse
import gzip
import json
from hashlib import sha256
from math import expm1, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
COUNT_LOG = log(2 * 65_536 / 0.005)
REFERENCE_TAIL = 0.005 / 32
SQRT3 = sqrt(3)
SIGNS = ("+", "-")
SETTINGS = ("plus", "minus", "real")


def radius(n, width):
    return width * sqrt(COUNT_LOG / (2 * n)) + 2e-12


def sorted_bounds(readings):
    return [
        min(value - error for value, error in readings),
        max(value + error for value, error in readings),
    ]


def count_total(counts, length):
    assert len(counts) == length
    assert all(type(count) is int and count >= 0 for count in counts)
    return sum(counts)


def bank_outcomes(bank, starts, writer):
    """Keep receiver outcomes on successful transfers with their gateway sign."""
    assert len(bank) == (4 if writer else 1)
    assert sum(count_total(row, 17) for row in bank) == starts
    outcomes = {}
    for sign, start in zip(SIGNS, (3, 10), strict=True):
        assert not any(row[start] or row[start + 1] or row[start + 3] for row in bank)
        terminals = [row[start + 4 : start + 7] for row in bank]
        if writer:
            assert not any(
                sum(terminal) for i, terminal in enumerate(terminals) if i != 1
            )
        else:
            assert bank[0][:3] == [0, 0, 0]
        counts = [sum(column) for column in zip(*terminals, strict=True)]
        assert sum(counts) > 0
        outcomes[sign] = counts
    return outcomes


def polarization(counts, basis):
    n = sum(counts)
    estimate = counts[0] / n if basis == "axis" else (counts[0] - counts[1]) / (2 * n)
    return estimate, radius(n, 1)


def first_moment(counts):
    n = sum(counts)
    identity, plus, minus = counts
    return ((identity - (plus + minus) / 2) / n, radius(n, 1.5)), (
        SQRT3 * (plus - minus) / (2 * n),
        radius(n, SQRT3),
    )


def references(fidelity, n):
    """Trace-norm allowances from zero failures against a pure standard."""
    assert set(fidelity) == {"axis", *SETTINGS}
    errors = {}
    for target, counts in fidelity.items():
        assert count_total(counts, 2) == n and counts == [n, 0]
        errors[target] = 2 * sqrt(-expm1(log(REFERENCE_TAIL) / n))
    return errors


def forecast(polarizations, arm):
    p, p_error = polarizations["axis"]
    d, d_error = polarizations["linear"]
    t, t_error = polarizations["circular"]
    if arm == "real":
        return ((p + d) / 2, (p_error + d_error) / 2), (-t / 2, t_error / 2)
    handedness = 1 if arm == "plus" else -1
    return ((p + handedness * t) / 2, (p_error + t_error) / 2), (
        handedness * d / 2,
        d_error / 2,
    )


def verify_plane(raw, starts, writer, trace_norm):
    tomography = {
        name: bank_outcomes(bank, starts, writer)
        for name, bank in raw["tomography"].items()
    }
    cycle = {
        name: bank_outcomes(bank, starts, writer) for name, bank in raw["cycle"].items()
    }
    assert set(tomography) == {"axis", "linear", "circular"}
    assert set(cycle) == set(SETTINGS)
    report = {}
    for sign in SIGNS:
        polarizations = {
            basis: polarization(counts[sign], basis)
            for basis, counts in tomography.items()
        }
        t, t_error = polarizations["circular"]
        assert abs(t) <= t_error  # These arriving preparations are real.
        observations = {}
        for arm in SETTINGS:
            actual = first_moment(cycle[arm][sign])
            prediction = forecast(polarizations, arm)
            allowance = trace_norm["axis"] + trace_norm[arm]
            for (value, error), (expected, expected_error) in zip(
                actual, prediction, strict=True
            ):
                assert abs(value - expected) <= error + expected_error + allowance
            if arm == "real":
                assert abs(actual[1][0]) <= actual[1][1] + allowance
            observations[arm] = {
                "arrivals": sum(cycle[arm][sign]),
                "X": actual[0],
                "Y": actual[1],
                "predicted_X": prediction[0],
                "predicted_Y": prediction[1],
                "reference_trace_norm": allowance,
            }
        first = observations["plus"]["Y"]
        opposite = observations["minus"]["Y"]
        assert abs(first[0] + opposite[0]) <= (
            first[1]
            + opposite[1]
            + 2 * trace_norm["axis"]
            + trace_norm["plus"]
            + trace_norm["minus"]
        )
        axis = tomography["axis"][sign]
        axis_n = sum(axis)
        report[sign] = {
            "tomography": polarizations,
            "axis_populations": [(count / axis_n, radius(axis_n, 1)) for count in axis],
            "cycle": observations,
        }
    return report


def purity_bands(raw, starts):
    assert set(raw) == set(SIGNS)
    report = {}
    for sign, counts in raw.items():
        assert count_total(counts, 3) == starts
        _, yes, no = counts
        n = yes + no
        assert n > 0 and no == 0
        report[sign] = {"pairs_arrived": n, "purity_lower": 1 - 2 * radius(n, 1)}
    return report


def verify_sources(cases):
    """Summarize source and control signatures at the fixed ordered plane 0–2."""
    writer_pins = []
    writer_turned = []
    writer_vacancies = []
    archive_positive = []
    archive_negative = []
    real_controls = []
    all_forwards = []
    reference_errors = []
    for name, case in cases.items():
        for plane, branches in case["planes"].items():
            for sign, branch in branches.items():
                plus = branch["cycle"]["plus"]["Y"]
                real = branch["cycle"]["real"]
                real_controls.append(real["Y"])
                all_forwards.append(plus)
                reference_errors.append(real["reference_trace_norm"])
                if name.endswith("/matched_vacancy"):
                    assert abs(plus[0]) <= plus[1]
                if plane != "02":
                    continue
                if case["kind"] == "L13":
                    label = f"{name}/{sign}"
                    if plus[0] - plus[1] > 0:
                        archive_positive.append((label, plus))
                    if plus[0] + plus[1] < 0:
                        archive_negative.append((label, plus))
                else:
                    role = name.rsplit("/", 1)[-1]
                    bins = {
                        "pin": writer_pins,
                        "pin_half_turn": writer_turned,
                        "matched_vacancy": writer_vacancies,
                    }
                    bins[role].append(plus)
    assert len(writer_pins) == len(writer_turned) == len(writer_vacancies) == 4
    pin_upper = max(value + error for value, error in writer_pins)
    reversal_lower = min(value - error for value, error in writer_turned)
    assert pin_upper < 0 < reversal_lower
    assert archive_positive and archive_negative
    assert len(archive_positive) + len(archive_negative) == 16
    for name, case in cases.items():
        if not name.endswith("/pin_half_turn"):
            continue
        pin = cases[name.removesuffix("_half_turn")]
        for plane in ("01", "02", "12"):
            for sign in SIGNS:
                before = pin["planes"][plane][sign]
                after = case["planes"][plane][sign]
                for (v, e), (w, f) in zip(
                    before["axis_populations"], after["axis_populations"], strict=True
                ):
                    assert abs(w - v) <= e + f
                for p_basis in ("circular", "linear"):
                    v, e = before["tomography"][p_basis]
                    w, f = after["tomography"][p_basis]
                    relation = -1 if plane.startswith("0") else 1
                    assert abs(w - relation * v) <= e + f
                initial = before["cycle"]["plus"]
                changed = after["cycle"]["plus"]
                for component in ("X", "Y"):
                    v, e = initial[component]
                    w, f = changed[component]
                    relation = -1 if component == "Y" and plane.startswith("0") else 1
                    assert abs(w - relation * v) <= (
                        e
                        + f
                        + initial["reference_trace_norm"]
                        + changed["reference_trace_norm"]
                    )
    return {
        "writer_pin_Y": sorted_bounds(writer_pins),
        "writer_half_turn_Y": sorted_bounds(writer_turned),
        "writer_vacancy_Y": sorted_bounds(writer_vacancies),
        "archive_positive_signs": [label for label, _ in archive_positive],
        "archive_negative_signs": [label for label, _ in archive_negative],
        "archive_largest_positive_lower": max(v - e for _, (v, e) in archive_positive),
        "archive_smallest_negative_upper": min(v + e for _, (v, e) in archive_negative),
        "real_control_abs_Y_upper": max(abs(v) + e for v, e in real_controls),
        "maximum_Y_count_radius": max(e for _, e in all_forwards),
        "reference_trace_norm_max": max(reference_errors),
    }


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    sources = {
        "design_sha256": HERE / "DESIGN.md",
        "acquisition_sha256": HERE / "measure.py",
        "formation_sha256": HERE.parent / "transported_phase/formation.json",
        "transport_code_sha256": HERE.parent / "transported_phase/measure.py",
        "writer_source_sha256": HERE.parent / "flux_work/RECORDS.json",
    }
    for key, path in sources.items():
        assert sha256(path.read_bytes()).hexdigest() == data[key]
    assert data["planes"] == [[0, 1], [0, 2], [1, 2]]
    assert len(data["stations"]) == 2
    assert sum(len(s["fidelity"]) for s in data["stations"]) * 4 <= 32
    stations = {}
    for station in data["stations"]:
        station_cases = {}
        for name, case in station["cases"].items():
            kind = case["kind"]
            assert kind in ("writer", "L13") and name.startswith(kind + "/")
            planes = {}
            for (i, j), raw, ref in zip(
                data["planes"], case["planes"], station["fidelity"], strict=True
            ):
                trace_norm = references(ref, data["reference_shots"])
                planes[f"{i}{j}"] = verify_plane(
                    raw, data["single_shots"], kind == "writer", trace_norm
                )
            result = {"kind": kind, "planes": planes}
            if kind == "L13":
                result["purity"] = purity_bands(case["purity"], data["purity_shots"])
            station_cases[name] = result
        assert sum(case["kind"] == "L13" for case in station_cases.values()) == 8
        summary = verify_sources(station_cases)
        summary["L13_min_purity_lower"] = min(
            result["purity_lower"]
            for case in station_cases.values()
            for result in case.get("purity", {}).values()
        )
        stations[str(station["label"])] = {"summary": summary, "cases": station_cases}
    assert len(stations) == 2
    first, second = stations.values()
    for key in ("archive_positive_signs", "archive_negative_signs"):
        assert set(first["summary"][key]) == set(second["summary"][key])
    return stations


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--details", action="store_true", help="Print every receiver interval."
    )
    args = parser.parse_args()
    receipt = read()
    print(
        json.dumps(
            receipt if args.details else {k: v["summary"] for k, v in receipt.items()},
            indent=2,
        )
    )
