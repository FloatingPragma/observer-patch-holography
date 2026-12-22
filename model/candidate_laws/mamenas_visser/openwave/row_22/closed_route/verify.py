"""Reduce the original-start counts without the acquisition or instrument code."""

import gzip
import json
from hashlib import file_digest
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAMILY = 65_536
LOG_BUDGET = log(2 * FAMILY / 0.01)
SIGN_LABELS = ("+", "-")
PANELS = ("axis", "01", "02", "12")
BASE_ARMS = ("start", "backtrack", "reorder", "adjoint", "positive")
NULL_ARMS = {"adjoint", "positive", "face_forward_inverse"}


def sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def radius(n, rounding=0):
    assert n > 0
    return sqrt(LOG_BUDGET / (2 * n)) + rounding


def commissioning(refusals, total, writer):
    if writer:
        for count, expected in zip(refusals, (4 / 9, 2 / 9, 2 / 9), strict=True):
            assert abs(count / total - expected) <= radius(total, 2e-13)
    else:
        assert refusals == (0, 0, 0)


def decode_bank(bank, starts, writer, contacts, booked_sign):
    """Check row support and recover the two gateway-sign terminal histograms."""
    nrows = 4 if writer else 1
    stride = 4 + 8 * contacts + 3
    assert len(bank) == nrows
    for row in bank:
        assert len(row) == 3 + 2 * stride
        assert all(type(count) is int and count >= 0 for count in row)
    counts = tuple(map(sum, zip(*bank, strict=True)))
    assert sum(counts) == starts
    commissioning(counts[:3], starts, writer)
    expected_sign_index = 0 if booked_sign == 1 else 1
    accept_local = 4 * expected_sign_index + 1  # Move, tag (0,1).
    result = {}
    commission_hits = starts - sum(counts[:3])
    rounding = 8e-14 * (36 if writer else 4) * 4**contacts
    for s, label in enumerate(SIGN_LABELS):
        offset = 3 + s * stride
        gateway = counts[offset : offset + 4]
        assert gateway[0] == gateway[1] == gateway[3] == 0
        local = counts[offset + 4 : offset + stride - 3]
        terminal = counts[offset + stride - 3 : offset + stride]
        if writer:
            for i, row in enumerate(bank):
                if i != 1:  # Coded odd is the only completed writer preparation.
                    assert not any(row[offset + stride - 3 : offset + stride])
        gateway_hits = sum(local) + sum(terminal)
        for n in (gateway[2], gateway_hits):
            assert abs(n / commission_hits - 0.25) <= radius(commission_hits, rounding)

        remaining = gateway_hits
        for step in range(contacts):
            bins = local[8 * step : 8 * (step + 1)]
            for i, count in enumerate(bins):
                if i == accept_local or i % 4 in (0, 3):
                    assert count == 0
                else:
                    assert abs(count / remaining - 0.25) <= radius(remaining, rounding)
            remaining -= sum(bins)
        assert remaining == sum(terminal)
        error = radius(remaining, rounding)
        result[label] = {
            "arrivals": remaining,
            "probabilities": [count / remaining for count in terminal],
            "radius": error,
        }
    return result


def routes_for(case):
    root, neighbour = case["root"], case["neighbour"]
    assert root != neighbour
    out = dict.fromkeys(BASE_ARMS, [root, neighbour, root])
    out["start"] = [root]
    if case["face"] is not None:
        face = case["face"]
        if len(face) == 4:
            assert face[0] == face[-1]
            face = face[:-1]
        assert len(face) == len(set(face)) == 3 and root in face
        a, b = sorted(set(face) - {root})
        forward = [root, a, b, root]
        reverse = forward[::-1]
        join = forward + reverse[1:]
        out.update(
            face_forward=forward,
            face_reverse=reverse,
            face_three=[root] + forward[1:] * 3,
            face_forward_reverse=join,
            face_forward_inverse=join,
        )
    return out


def read_arm(arm, route, data, writer):
    contacts = len(route) - 1
    assert data["route"] == route
    expected_sign = 1 if arm == "positive" else -1
    if contacts:
        assert data["route_sign"] == expected_sign
    assert data["starts"] == 2 ** (26 + 2 * contacts)
    tape = data["generator_tape"]
    assert len(tape) == contacts
    assert all(
        len(edge) == 2 and all(type(p) is int and 0 <= p < 12 for p in edge)
        for edge in tape
    )
    assert set(data["panels"]) == set(PANELS)
    return {
        name: decode_bank(
            data["panels"][name], data["starts"], writer, contacts, expected_sign
        )
        for name in PANELS
    }


def comparison(start, observed, sign):
    records = []
    for panel in PANELS:
        left, right = start[panel][sign], observed[panel][sign]
        error = left["radius"] + right["radius"]
        for i, (p, q) in enumerate(
            zip(left["probabilities"], right["probabilities"], strict=True)
        ):
            delta = q - p
            records.append((abs(delta) - error, panel, i, delta, error))
    lower, panel, outcome, delta, error = max(records, key=lambda row: row[0])
    return {
        "max_abs_difference_lower": max(0.0, lower),
        "max_abs_difference_upper": max(abs(row[3]) + row[4] for row in records),
        "strongest_panel": panel,
        "strongest_outcome": outcome,
        "difference": delta,
        "difference_interval": [delta - error, delta + error],
        "min_arrivals": min(panel[sign]["arrivals"] for panel in observed.values()),
    }


def comparison_group(cases):
    """Pool confidence bounds while retaining the stronger resolved witness."""
    grouped = {}
    for case in cases.values():
        for name, signs in case.items():
            grouped.setdefault(name, []).extend(signs.values())
    return {
        arm: {
            "branches": len(rows),
            "resolved": sum(row["max_abs_difference_lower"] > 0 for row in rows),
            "lower_range": [
                min(row["max_abs_difference_lower"] for row in rows),
                max(row["max_abs_difference_lower"] for row in rows),
            ],
            "upper_max": max(row["max_abs_difference_upper"] for row in rows),
            "min_arrivals": min(row["min_arrivals"] for row in rows),
        }
        for arm, rows in grouped.items()
    }


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    for key, path in {
        "design_sha256": HERE / "DESIGN.md",
        "acquisition_sha256": HERE / "measure.py",
        "formation_sha256": HERE.parent / "transported_phase/formation.json",
        "transport_code_sha256": HERE.parent / "transported_phase/measure.py",
        "writer_source_sha256": HERE.parent / "flux_work/RECORDS.json",
    }.items():
        assert data[key] == sha(path)
    assert len(data["stations"]) == 2
    assert len({station["label"] for station in data["stations"]}) == 2
    assert len({station["seed"] for station in data["stations"]}) == 2
    stations = {}
    cohorts = {"writer_pin": {}, "writer_vacancy": {}, "L13": {}}
    count_budget = 0
    for station in data["stations"]:
        assert len(station["cases"]) == 12
        station_cases = {}
        for name, case in station["cases"].items():
            writer = case["kind"] == "writer"
            assert name.startswith("writer/" if writer else "L13/")
            routes = routes_for(case)
            assert set(case["arms"]) == set(routes)
            arms = {
                key: read_arm(key, routes[key], record, writer)
                for key, record in case["arms"].items()
            }
            count_budget += len(PANELS) * sum(
                13 + 6 * (len(r) - 1) for r in routes.values()
            )
            rows = {}
            for key, arm in arms.items():
                if key == "start":
                    continue
                rows[key] = {s: comparison(arms["start"], arm, s) for s in SIGN_LABELS}
                if key in NULL_ARMS or name.endswith("/matched_vacancy"):
                    assert not any(
                        r["max_abs_difference_lower"] for r in rows[key].values()
                    )
            station_cases[name] = rows
            if writer:
                cohort = (
                    "writer_vacancy"
                    if name.endswith("/matched_vacancy")
                    else "writer_pin"
                )
            else:
                cohort = "L13"
            cohorts[cohort][f"{station['label']}/{name}"] = rows
        stations[str(station["label"])] = station_cases
    assert count_budget <= FAMILY
    return {
        "primitive_count_budget": count_budget,
        "cohorts": {key: comparison_group(rows) for key, rows in cohorts.items()},
        "stations": stations,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
