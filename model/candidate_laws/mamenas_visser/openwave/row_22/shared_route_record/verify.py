"""Independently reduce shared-route records using only the Python standard library."""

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
QUADRATURES = ("x", "y", "y_plus", "y_minus")
WORDS = set(product((1, -1), repeat=3))
STRIDE = 32


def sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def radius(n, width=1, rounding=0):
    assert n > 0
    return width * sqrt(LOG_BUDGET / (2 * n)) + rounding


def signed(counts, rounding):
    positive, negative = counts
    n = positive + negative
    return (positive - negative) / n, radius(n, width=2, rounding=rounding)


def verify_counts(row, width):
    assert len(row) == width
    assert all(type(count) is int and count >= 0 for count in row)
    return sum(row)


def decode_bank(bank, starts, writer, signs, private=False):
    assert len(bank) == (4 if writer else 1)
    assert sum(verify_counts(row, 67) for row in bank) == starts
    counts = tuple(map(sum, zip(*bank, strict=True)))
    refusals = counts[:3]
    if writer:
        for count, expected in zip(refusals, (4 / 9, 2 / 9, 2 / 9), strict=True):
            assert abs(count / starts - expected) <= radius(starts, rounding=2e-13)
    else:
        assert not any(refusals)

    commission_hits = starts - sum(refusals)
    rounding = 8e-14 * (36 if writer else 4) * 64
    reports = {}
    public = list(refusals)
    for index, sign in enumerate(GATEWAY_SIGNS):
        begin = 3 + index * STRIDE
        away = counts[begin : begin + 4]
        assert away[0] == away[1] == away[3] == 0
        failures = counts[begin + 4 : begin + 28]
        terminals = counts[begin + 28 : begin + 32]
        if writer:
            for work_outcome, row in enumerate(bank):
                if work_outcome != 1:
                    assert not any(row[begin + 28 : begin + 32])

        remaining = sum(failures) + sum(terminals)
        for n in (away[2], remaining):
            assert abs(n / commission_hits - 0.25) <= radius(
                commission_hits, rounding=rounding
            )
        for step, booked in enumerate(signs):
            accept = (0 if booked == 1 else 4) + 1  # selected sign and 01 move
            bins = failures[8 * step : 8 * (step + 1)]
            for i, count in enumerate(bins):
                if i == accept or i % 4 in (0, 3):
                    assert count == 0
                else:
                    assert abs(count / remaining - 0.25) <= radius(
                        remaining, rounding=rounding
                    )
            remaining -= sum(bins)
        assert remaining == sum(terminals)
        if private:
            tagged = [sum(terminals[:2]), sum(terminals[2:])]
            assert abs(tagged[0] / remaining - 0.5) <= radius(
                remaining, rounding=rounding
            )
            for left, right in (terminals[:2], terminals[2:]):
                v, error = signed((left, right), rounding * 2)
                assert abs(v) <= error
            outcome = (terminals[0] + terminals[2], terminals[1] + terminals[3])
        else:
            assert not any(terminals[2:])
            outcome = terminals[:2]
        mean, error = signed(outcome, rounding)
        reports[sign] = {"arrivals": remaining, "mean": mean, "radius": error}

        # Recombination readouts are separate from the shared path tape.
        public.extend((away[2], *failures, remaining))
    public.extend(map(sum, bank))
    return reports, public


def product_interval(factors):
    # Both quadratures are affine in any single coordinate with all the others fixed.
    corners = [
        tuple(complex(x, y) for x, y in product(factor["x"], factor["y"]))
        for factor in factors
    ]
    values = [prod(ends) for ends in product(*corners)]
    return {
        "x": (min(z.real for z in values), max(z.real for z in values)),
        "y": (min(z.imag for z in values), max(z.imag for z in values)),
    }


def compare_prediction(observed, predicted):
    value, error = observed["mean"], observed["radius"]
    low, high = predicted
    assert value + error >= low - 2e-12
    assert value - error <= high + 2e-12


def read_word(word, starts, calibration_starts, writer):
    signs = tuple(word["signs"])
    assert signs in WORDS and all(type(item) is int for item in signs)
    records = word["records"]
    assert set(records) == {"cw", "ccw", "coarse", "private"}
    raw_calibrations = word["calibrations"]
    assert set(raw_calibrations) == set(GATEWAY_SIGNS)
    calibrations = {}
    for sign, lists in raw_calibrations.items():
        assert len(lists) == 3
        factors = []
        for stock in lists:
            assert set(stock) == {"x", "y"}
            factor = {}
            for q, row in stock.items():
                assert verify_counts(row, 2) == calibration_starts
                estimate, error = signed(row, 2e-13)
                factor[q] = (max(-1, estimate - error), min(1, estimate + error))
            factors.append(factor)
        calibrations[sign] = factors

    _, cw = decode_bank(records["cw"], starts, writer, signs)
    _, ccw = decode_bank(records["ccw"], starts, writer, signs)
    directional = [
        abs(left - right) / starts for left, right in zip(cw, ccw, strict=True)
    ]
    joint_error = 2 * radius(starts, rounding=8e-13)
    assert max(directional) <= joint_error

    report = {}
    for arm in ("coarse", "private"):
        assert set(records[arm]) == set(QUADRATURES)
        rows = {}
        for q in QUADRATURES:
            signs_observed, _ = decode_bank(
                records[arm][q], starts, writer, signs, private=arm == "private"
            )
            rows[q] = signs_observed
        report[arm] = rows

    by_sign = {}
    for sign, factors in calibrations.items():
        bounds = product_interval(factors)
        predictions = {
            "x": bounds["x"],
            "y": bounds["y"],
            "y_plus": bounds["x"],
            "y_minus": (-bounds["x"][1], -bounds["x"][0]),
        }
        for q, predicted in predictions.items():
            compare_prediction(report["coarse"][q][sign], predicted)
            compare_prediction(report["private"][q][sign], (0.0, 0.0))
        if not writer:
            compare_prediction(report["coarse"]["y"][sign], (0.0, 0.0))
        if signs == (1, 1, 1):
            for q, target in (
                ("x", 1.0),
                ("y", 0.0),
                ("y_plus", 1.0),
                ("y_minus", -1.0),
            ):
                compare_prediction(report["coarse"][q][sign], (target, target))
        if signs == (1, -1, 1):
            assert factors[0]["x"][1] == 1.0
            assert factors[0]["y"][0] <= 0 <= factors[0]["y"][1]
            assert bounds["x"][0] > 0
            assert (
                report["coarse"]["x"][sign]["mean"]
                + report["coarse"]["x"][sign]["radius"]
                < factors[0]["x"][0]
            )
        by_sign[sign] = {
            "independent_factors": factors,
            "independent_product": bounds,
            "coarse": {q: report["coarse"][q][sign] for q in QUADRATURES},
            "private": {q: report["private"][q][sign] for q in QUADRATURES},
        }
    return {
        "gateway_signs": by_sign,
        "max_public_direction_difference": max(directional),
    }


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    for key, path in {
        "design_sha256": HERE / "DESIGN.md",
        "acquisition_sha256": HERE / "measure.py",
        "formation_sha256": HERE.parent / "transported_phase/formation.json",
        "closed_route_code_sha256": HERE.parent / "closed_route/measure.py",
        "transport_code_sha256": HERE.parent / "transported_phase/measure.py",
        "writer_source_sha256": HERE.parent / "flux_work/RECORDS.json",
        "encoded_code_sha256": HERE.parent / "encoded_cycle/measure.py",
    }.items():
        assert data[key] == sha(path)
    assert data["shots"] == 2**34 and data["calibration_shots"] == 2**23
    with gzip.open(HERE.parent / "closed_route/records.json.gz", "rt") as previous:
        saved = json.load(previous)
    assert saved["formation_sha256"] == data["formation_sha256"]
    cohorts = {str(station["label"]): station["cases"] for station in saved["stations"]}
    assert len(data["stations"]) == 2
    assert len({station["label"] for station in data["stations"]}) == 2
    assert len({station["seed"] for station in data["stations"]}) == 2

    stations = {}
    primitive_budget = 0
    observed = []
    maximum_directional = 0.0
    for station in data["stations"]:
        label = str(station["label"])
        assert set(station["cases"]) == set(cohorts[label])
        cases = {}
        for name, case in station["cases"].items():
            prior = cohorts[label][name]
            assert all(prior[key] == case[key] for key in ("kind", "root", "face"))
            writer = case["kind"] == "writer"
            if case["face"] is None:
                assert not case.get("words")
                cases[name] = None
                continue
            assert len(case["words"]) == 8
            assert {tuple(word["signs"]) for word in case["words"]} == WORDS
            words = {}
            for word in case["words"]:
                key = "".join("+" if sign == 1 else "-" for sign in word["signs"])
                output = read_word(
                    word, data["shots"], data["calibration_shots"], writer
                )
                words[key] = output
                maximum_directional = max(
                    maximum_directional, output["max_public_direction_difference"]
                )
                for sign, branch in output["gateway_signs"].items():
                    observed.append((label, name, key, sign, branch))
                # The ten route banks read 4 gateway, 18 stage and 2 fringe
                # means apiece. Add writer commission, private tag/within-tag
                # means, two directional public profiles and the calibrations.
                per_bank = 24 + (3 if writer else 0)
                per_public = 22 + (7 if writer else 0)
                primitive_budget += 10 * per_bank + 4 * 6 + 2 * per_public + 12
            cases[name] = words
        stations[label] = cases
    assert primitive_budget <= FAMILY

    def minimum_bound(rows, arm, quadrature):
        return min(
            r[4][arm][quadrature]["mean"] - r[4][arm][quadrature]["radius"]
            for r in rows
        )

    middle = [entry for entry in observed if entry[2] == "+-+"]
    all_plus = [entry for entry in observed if entry[2] == "+++"]
    negative = [
        (label, name, word, sign, branch["coarse"]["x"])
        for label, name, word, sign, branch in observed
        if name.startswith("L13/")
        and branch["coarse"]["x"]["mean"] + branch["coarse"]["x"]["radius"] < 0
    ]
    assert negative
    return {
        "primitive_count_budget": primitive_budget,
        "conditional_branches": len(observed),
        "max_public_direction_difference": maximum_directional,
        "all_plus_x_lower": minimum_bound(all_plus, "coarse", "x"),
        "all_plus_y_signed_lower": min(
            r[4]["coarse"][q]["mean"] * sign - r[4]["coarse"][q]["radius"]
            for r in all_plus
            for q, sign in (("y_plus", 1), ("y_minus", -1))
        ),
        "middle_pulse_x": [
            minimum_bound(middle, "coarse", "x"),
            max(
                r[4]["coarse"]["x"]["mean"] + r[4]["coarse"]["x"]["radius"]
                for r in middle
            ),
        ],
        "middle_pulse_independent_overlap": [
            min(r[4]["independent_product"]["x"][0] for r in middle),
            max(r[4]["independent_product"]["x"][1] for r in middle),
        ],
        "L13_native_y_abs_upper": max(
            abs(r[4]["coarse"]["y"]["mean"]) + r[4]["coarse"]["y"]["radius"]
            for r in observed
            if r[1].startswith("L13/")
        ),
        "writer_native_y_largest_lower": max(
            abs(r[4]["coarse"]["y"]["mean"]) - r[4]["coarse"]["y"]["radius"]
            for r in observed
            if r[1].startswith("writer/")
        ),
        "private_abs_upper": max(
            abs(r[4]["private"][q]["mean"]) + r[4]["private"][q]["radius"]
            for r in observed
            for q in QUADRATURES
        ),
        "minimum_terminal_arrivals": min(
            r[4][arm][q]["arrivals"]
            for r in observed
            for arm in ("coarse", "private")
            for q in QUADRATURES
        ),
        "negative_archive_branches": negative,
        "stations": stations,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
