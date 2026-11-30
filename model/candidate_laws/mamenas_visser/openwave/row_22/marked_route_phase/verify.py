"""Independently reduce marked-only preparation and route counts."""

import gzip
import json
from hashlib import file_digest
from itertools import product
from math import log, prod, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAMILY = 65_536
LOG_BUDGET = log(2 * FAMILY / 0.01)
GATEWAY_SIGNS = ("+", "-")
PLANES = ("01", "02", "12")
ARMS = ("native", "plus", "minus", "mixed")
QUADRATURES = ("y", "reversed_y")
WORDS = set(product((1, -1), repeat=3))


def sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def radius(n, width=1, rounding=0):
    assert n > 0
    return width * sqrt(LOG_BUDGET / (2 * n)) + rounding


def check_row(row, width):
    assert len(row) == width
    assert all(type(n) is int and n >= 0 for n in row)
    return sum(row)


def mean_interval(value, error):
    return max(-1.0, value - error), min(1.0, value + error)


def bounds(readout):
    return mean_interval(readout["mean"], readout["radius"])


def signed(bins, rounding):
    n = sum(bins)
    assert n > 0
    return {
        "arrivals": n,
        "mean": (bins[0] - bins[1]) / n,
        "radius": radius(n, width=2, rounding=rounding),
    }


def negate(interval):
    low, high = interval
    return -high, -low


def product_interval(*intervals):
    values = [prod(ends) for ends in product(*intervals)]
    return min(values), max(values)


def intersects(one, other):
    # Allow only double-precision evaluation slack in endpoint comparisons.
    assert max(one[0], other[0]) <= min(one[1], other[1]) + 2e-12


def decode_bank(bank, starts, writer, signs=()):
    route = bool(signs)
    steps = len(signs)
    stride = 32 if route else 7
    assert len(bank) == (4 if writer else 1)
    assert sum(check_row(row, 3 + 2 * stride) for row in bank) == starts
    counts = tuple(map(sum, zip(*bank, strict=True)))
    refusals = counts[:3]
    if writer:
        for observed, expected in zip(refusals, (4 / 9, 2 / 9, 2 / 9), strict=True):
            assert abs(observed / starts - expected) <= radius(starts, rounding=2e-13)
    else:
        assert not any(refusals)
    admitted = starts - sum(refusals)
    rounding = 8e-14 * (36 if writer else 4) * 4**steps
    results = {}
    for index, label in enumerate(GATEWAY_SIGNS):
        start = 3 + index * stride
        terminal_start = start + 4 + 8 * steps
        gateway = counts[start : start + 4]
        assert gateway[0] == gateway[1] == gateway[3] == 0
        local = counts[start + 4 : terminal_start]
        terminal = counts[terminal_start : start + stride]
        if writer:
            for k, row in enumerate(bank):
                if k != 1:  # Only the coded-odd writer can contribute a terminal.
                    assert not any(row[terminal_start : start + stride])
        remaining = sum(local) + sum(terminal)
        for count in (gateway[2], remaining):
            assert abs(count / admitted - 0.25) <= radius(admitted, rounding=rounding)

        for index, chosen in enumerate(signs):
            keep = (0 if chosen == 1 else 4) + 1
            stage = local[8 * index : 8 * (index + 1)]
            for k, count in enumerate(stage):
                if k == keep or k % 4 in (0, 3):
                    assert count == 0
                else:
                    assert abs(count / remaining - 0.25) <= radius(
                        remaining, rounding=rounding
                    )
            remaining -= sum(stage)
        assert remaining == sum(terminal)
        if route:
            assert not any(terminal[2:])
            results[label] = signed(terminal[:2], rounding)
        else:
            results[label] = {
                **signed(terminal, rounding),
                "probabilities": [count / remaining for count in terminal],
                "probability_radius": radius(remaining, rounding=rounding),
            }
    return results


def arrival_reads(raw, starts, writer, vacancy):
    assert set(raw) == set(ARMS)
    marks = {}
    for arm, reads in raw.items():
        assert set(reads) == set(PLANES)
        marks[arm] = {
            plane: decode_bank(reads[plane], starts, writer) for plane in PLANES
        }
    for plane in PLANES:
        for sign in GATEWAY_SIGNS:
            rows = {arm: marks[arm][plane][sign] for arm in ARMS}
            intersects(bounds(rows["plus"]), negate(bounds(rows["minus"])))
            for arm in ARMS if vacancy else ("native", "mixed"):
                intersects(bounds(rows[arm]), (0.0, 0.0))
            # Swapping the plate conjugates the circular projections and leaves
            # the complementary Cartesian population invariant for all four arms.
            plus, minus = rows["plus"], rows["minus"]
            p, q = plus["probabilities"], minus["probabilities"]
            error = plus["probability_radius"] + minus["probability_radius"]
            assert all(
                abs(x - y) <= error for x, y in zip(p, (q[1], q[0], q[2]), strict=True)
            )
            for arm in ("native", "mixed"):
                assert abs(p[2] - rows[arm]["probabilities"][2]) <= (
                    plus["probability_radius"] + rows[arm]["probability_radius"]
                )
    return marks


def bench(bank, starts):
    assert check_row(bank, 2) == starts
    return signed(bank, rounding=2e-13)


def predict(coefficients, hosts, spectra):
    terms = [
        product_interval(coefficient, spectral)
        for coefficient, spectral in zip(coefficients, spectra, strict=True)
    ]
    marked = sum(term[0] for term in terms), sum(term[1] for term in terms)
    return product_interval(marked, *hosts)


def read_word(raw, marks, starts, calibration_starts, writer, vacancy):
    signs = tuple(raw["signs"])
    assert signs in WORDS and all(type(value) is int for value in signs)
    assert len(raw["coefficients"]) == 3 and len(raw["hosts"]) == 2
    coefficients = [
        bounds(bench(row, calibration_starts)) for row in raw["coefficients"]
    ]
    hosts = [bounds(bench(row, calibration_starts)) for row in raw["hosts"]]
    assert set(raw["records"]) == set(ARMS)
    assert set(raw["cubic"]) == {"plus", "minus"}
    route = {}
    for arm, reads in raw["records"].items():
        assert set(reads) == set(QUADRATURES)
        route[arm] = {
            name: decode_bank(reads[name], starts, writer, signs)
            for name in QUADRATURES
        }
    for arm in ("plus", "minus"):
        assert set(raw["cubic"][arm]) == set(GATEWAY_SIGNS)

    results = {}
    for sign in GATEWAY_SIGNS:
        by_arm = {}
        for arm in ARMS:
            forward, reversed_ = (route[arm][name][sign] for name in QUADRATURES)
            predicted = predict(
                coefficients,
                hosts,
                [bounds(marks[arm][plane][sign]) for plane in PLANES],
            )
            intersects(bounds(forward), predicted)
            intersects(bounds(reversed_), negate(predicted))
            intersects(bounds(forward), negate(bounds(reversed_)))
            if arm in {"native", "mixed"} or vacancy:
                for read in (forward, reversed_):
                    intersects(bounds(read), (0.0, 0.0))
            item = {"y": forward, "reversed_y": reversed_, "forecast": predicted}
            if arm in {"plus", "minus"}:
                cube = bench(raw["cubic"][arm][sign], calibration_starts)
                item["cubed_x"] = cube
                item["resolved_y_lower"] = max(
                    0, abs(forward["mean"]) - forward["radius"]
                )
                if item["resolved_y_lower"] > 0:
                    item["cubed_departure_lower"] = 1.0 - bounds(cube)[1]
                    assert item["cubed_departure_lower"] > 0
            by_arm[arm] = item
        for name in QUADRATURES:
            intersects(
                bounds(by_arm["plus"][name]), negate(bounds(by_arm["minus"][name]))
            )
        results[sign] = by_arm
    return {"coefficients": coefficients, "hosts": hosts, "gateway_signs": results}


def summary(rows):
    all_reads = list(rows)
    plated = [(key, row) for key, row in all_reads if key[-1] in {"plus", "minus"}]
    resolved = [(key, row) for key, row in plated if row["resolved_y_lower"] > 0]
    maximum = max(plated, key=lambda item: abs(item[1]["y"]["mean"]))
    return {
        "conditional_plated_reads": len(plated),
        "resolved_plated_reads": len(resolved),
        "strongest_y": [maximum[0], maximum[1]["y"]],
        "max_abs_y_resolved_lower": max(
            (row["resolved_y_lower"] for _, row in resolved), default=0
        ),
        "min_cubed_x_departure": min(
            (row["cubed_departure_lower"] for _, row in resolved), default=None
        ),
        "worst_null_abs_y_upper": max(
            (
                abs(row[q]["mean"]) + row[q]["radius"]
                for key, row in all_reads
                if key[-1] in {"native", "mixed"} or key[1].endswith("/matched_vacancy")
                for q in QUADRATURES
            )
        ),
    }


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    paths = {
        "design_sha256": HERE / "DESIGN.md",
        "acquisition_sha256": HERE / "measure.py",
        "formation_sha256": HERE.parent / "transported_phase/formation.json",
        "closed_route_code_sha256": HERE.parent / "closed_route/measure.py",
        "transport_code_sha256": HERE.parent / "transported_phase/measure.py",
        "writer_source_sha256": HERE.parent / "flux_work/RECORDS.json",
        "shared_route_code_sha256": HERE.parent / "shared_route_record/measure.py",
    }
    for key, path in paths.items():
        assert data[key] == sha(path)
    assert data["shots"] == 2**34 and data["calibration_shots"] == 2**23
    with gzip.open(HERE.parent / "shared_route_record/records.json.gz", "rt") as source:
        previous = json.load(source)
    assert previous["formation_sha256"] == data["formation_sha256"]
    assert previous["encoded_code_sha256"] == sha(
        HERE.parent / "encoded_cycle/measure.py"
    )
    old_cases = {str(s["label"]): s["cases"] for s in previous["stations"]}
    assert len(data["stations"]) == 2
    assert len({s["label"] for s in data["stations"]}) == 2
    assert len({s["seed"] for s in data["stations"]}) == 2
    stations = {}
    groups = {"writer_pin": [], "writer_vacancy": [], "L13": []}
    primitive_budget = 0
    for station in data["stations"]:
        lab = str(station["label"])
        assert set(station["cases"]) == set(old_cases[lab])
        cases = {}
        for name, case in station["cases"].items():
            prior = old_cases[lab][name]
            assert all(case[key] == prior[key] for key in ("kind", "root", "face"))
            if case["face"] is None:
                assert not case.get("words") and not case.get("arrivals")
                cases[name] = None
                continue
            writer = case["kind"] == "writer"
            vacancy = name.endswith("/matched_vacancy")
            group = "writer_vacancy" if vacancy else "writer_pin" if writer else "L13"
            marks = arrival_reads(case["arrivals"], data["shots"], writer, vacancy)
            assert len(case["words"]) == 8
            assert {tuple(word["signs"]) for word in case["words"]} == WORDS
            # Each of 12 arrival banks checks 4 gateway, 2 signed, and 6
            # binary means, plus the three commissioning bins on the writer.
            primitive_budget += 12 * (12 + 3 * writer)
            words = {}
            for raw in case["words"]:
                key = "".join("+" if n == 1 else "-" for n in raw["signs"])
                word = read_word(
                    raw,
                    marks,
                    data["shots"],
                    data["calibration_shots"],
                    writer,
                    vacancy,
                )
                words[key] = word
                # Per route bank: 4 gateway, 18 stage, 2 signed and optional
                # writer commission. Five independent factors plus 4 cube means.
                primitive_budget += 8 * (24 + 3 * writer) + 9
                for sign, arms in word["gateway_signs"].items():
                    for arm, row in arms.items():
                        groups[group].append(((lab, name, key, sign, arm), row))
            cases[name] = {"arrivals": marks, "words": words}
        stations[lab] = cases
    assert primitive_budget <= FAMILY
    summaries = {group: summary(rows) for group, rows in groups.items()}
    assert summaries["writer_pin"]["resolved_plated_reads"] > 0
    assert summaries["L13"]["resolved_plated_reads"] > 0
    assert summaries["writer_vacancy"]["resolved_plated_reads"] == 0
    return {
        "primitive_count_budget": primitive_budget,
        "cohorts": summaries,
        "stations": stations,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
