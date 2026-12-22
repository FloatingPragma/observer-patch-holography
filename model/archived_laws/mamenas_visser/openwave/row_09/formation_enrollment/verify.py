"""Independently reconstruct the formation-enrolled OW-09 observer result."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
FAMILY = 65536
SOURCE_FAMILY = 16384
THRESHOLD = 0.3
WINDINGS = {-2, -1, 1, 2}
EPSILON = 3e-10
PHASE_STOPS = 2**30
FLIGHT_STOPS = 2**59
PILOT_STOPS = 2**40
SOURCE_STOPS = 2**28
CELL_EDGES = (
    (0, 1), (0, 5), (0, 7), (0, 10), (0, 11), (1, 5), (1, 7), (1, 8), (1, 9), (2, 3),
    (2, 4), (2, 6), (2, 10), (2, 11), (3, 4), (3, 6), (3, 8), (3, 9), (4, 5), (4, 9),
    (4, 11), (5, 9), (5, 11), (6, 7), (6, 8), (6, 10), (7, 8), (7, 10), (8, 9), (10, 11),
)
AGES = 512


def require(condition, context):
    if not condition:
        raise ValueError(context)


def signed_radius(shots, family=FAMILY):
    return math.sqrt(2 * math.log(200 * family) / shots) + 1e-12


def event_interval(hits, shots):
    radius = math.sqrt(math.log(200 * SOURCE_FAMILY) / (2 * shots)) + 2e-12
    return max(0, hits / shots - radius), min(1, hits / shots + radius)


def count_total(counts):
    if isinstance(counts, list):
        return sum(count_total(entry) for entry in counts)
    require(type(counts) is int and counts >= 0, "invalid raw count")
    return counts


def interval_matches(found, expected, context):
    require(len(found) == 2 and all(
        math.isclose(a, b, rel_tol=0, abs_tol=EPSILON)
        for a, b in zip(found, expected, strict=True)
    ), context)


def contains(interval, value, context):
    require(interval[0] - EPSILON <= value <= interval[1] + EPSILON, context)


def golden_gap(sector, count):
    # Each native edge has |v+w|² = |v×w|² = 4(1+phi) in its triplet.
    # The two vectors in the axial generator are perpendicular.
    phi = (1 + (1 - 2 * sector) * math.sqrt(5)) / 2
    contrast_square = min(2, count / 2)
    return math.pi / 10 * math.sqrt((1 + phi) * contrast_square * (1 + contrast_square / 4))


def signed_phase(quadratures, error):
    modulus = abs(quadratures)
    require(modulus > error, "phase was unresolved")
    half_width = math.asin(error / modulus)
    angle = math.atan2(quadratures.imag, quadratures.real)
    return angle - half_width, angle + half_width


def ramsey_interval(axes, family=FAMILY, orientation=-1):
    counts = [axes[key]["draws"] for key in ("X", "Y")]
    totals = [count_total(pair) for pair in counts]
    require(totals == [PHASE_STOPS, PHASE_STOPS], "a Ramsey bank lost original starts")
    x, y = [(row[0] - row[1]) / total for row, total in zip(counts, totals, strict=True)]
    lo, hi = signed_phase(complex(x, y), math.sqrt(2) * signed_radius(totals[0], family))
    return (lo, hi) if orientation == 1 else (-hi, -lo)


def verify_fates(counts, stops, original):
    accepted = count_total(counts)
    failed = sum(count_total(stop["count"]) for stop in stops)
    require(accepted + failed == original, "an original start was lost")
    require(accepted > 0, "no terminal event resolved")
    return accepted


def spatial_interval(record, sites):
    quadratures = []
    errors = []
    for axis in ("X", "Y"):
        bank = record["banks"][axis]
        require(bank["original_starts"] == PILOT_STOPS, "a spatial bank lost original starts")
        draws = bank["draws"]
        total = verify_fates(draws, bank["terminal_stops"], bank["original_starts"])
        quadratures.append(1 - sites * draws[1] / total)
        errors.append(sites * signed_radius(total) / 2)
    result = signed_phase(complex(*quadratures), math.hypot(*errors))
    interval_matches(record["q_interval_99"], result, "spatial detector interval changed")
    return result


def correlation_interval(record):
    counts = record["launch_terminal_rail_counts"]
    total = verify_fates(counts, record["terminal_stops"], record["original_starts"])
    require(record["original_starts"] == FLIGHT_STOPS, "a flight bank lost original starts")
    require(total == record["accepted"], "motion denominator changed")
    ((rr, rl), (lr, ll)) = counts
    each_original = record["original_starts"] // 2
    for launch, row in enumerate(counts):
        rejected = sum(stop["count"] for stop in record["terminal_stops"] if stop["launch_rail"] == launch)
        require(sum(row) + rejected == each_original, "a launch rail lost an original start")
    signed = (rr + ll - rl - lr) / total
    radius = signed_radius(total)
    interval = max(-1, signed - radius), min(1, signed + radius)
    interval_matches(record["correlation_interval_99"], interval, "rail correlation interval changed")
    return interval


def measured_inertia(spatial, first, second):
    u_min, u_max = 1 - first[1], 1 - first[0]
    w_min, w_max = 1 - second[1], 1 - second[0]
    divisor_min, divisor_max = 4 * u_min - w_max, 4 * u_max - w_min
    require(divisor_min > 0, "unresolved motion inverse divisor")
    minimum = 1 - 2 * u_max**2 / divisor_min
    maximum = 1 - 2 * u_min**2 / divisor_max
    require(0 < minimum < maximum < 1, "unresolved squared speed")
    q_min, q_max = spatial
    if q_max < 0:
        q_min, q_max = -q_max, -q_min
    require(0 < q_min <= q_max < math.pi, "unresolved nonzero winding")
    low_sin = min(math.sin(q_min), math.sin(q_max))
    high_sin = 1 if q_min <= math.pi / 2 <= q_max else max(math.sin(q_min), math.sin(q_max))
    return low_sin * math.sqrt(1 / maximum - 1), high_sin * math.sqrt(1 / minimum - 1)


def verify_bundle(bundle, sites, sector, count):
    clock_record = bundle["clock"]
    clock = ramsey_interval(clock_record["banks"])
    contains(clock, golden_gap(1, 4), "independent fixed strong hand missed its booked turn")
    interval_matches(clock_record["elapsed_hand_angle_interval_99"], clock, "strong hand interval changed")
    require(clock[0] > 0, "clock duration is unresolved")
    gap = golden_gap(sector, count)
    require(gap > 0, "a degenerate booking was given a standing energy")
    standing = ramsey_interval(bundle["standing"])
    interval_matches(bundle["standing_gap_99"], standing, "standing detector interval changed")
    contains(standing, gap, "standing detector missed the native positive gap")
    panels = bundle["panels"]
    require(set(map(int, panels)) == WINDINGS, "a signed winding was dropped")
    inertias = {}
    for winding, panel in panels.items():
        spatial = spatial_interval(panel["spatial"], sites)
        winding_angle = math.tau * int(winding) / sites
        contains(spatial, winding_angle, "the spatial detector missed its held winding")
        first = correlation_interval(panel["first"])
        second = correlation_interval(panel["second"])
        motion_angle = math.acos(math.cos(gap) * math.cos(winding_angle))
        speed_square = (math.cos(gap) * math.sin(winding_angle) / math.sin(motion_angle))**2
        for lag, interval in enumerate((first, second), 1):
            exact = speed_square + (1 - speed_square) * math.cos(2 * lag * motion_angle)
            contains(interval, exact, "measured correlation missed the native motion law")
        inertia = measured_inertia(spatial, first, second)
        interval_matches(panel["inertia_interval_99"], inertia, "raw motion inertia interval changed")
        contains(inertia, math.tan(gap), "transport missed the independently calibrated standing line")
        require(max(standing[0], math.atan(inertia[0])) <= min(standing[1], math.atan(inertia[1])),
                "standing and motion readings disagreed")
        inertias[winding] = inertia
    return clock, inertias


def verify_labs(stations, summary):
    require(len(stations) == 2, "two observer stations are required")
    counts = Counter()
    bounds_by_k = {str(k): {"0": [float("inf"), 0], "1": [float("inf"), 0]} for k in range(1, 9)}
    for levels in stations.values():
        require(set(levels) == {"0", "1", "2"}, "a measured guide was dropped")
        for level, station in levels.items():
            sites = 8 << int(level)
            ports = station["port_ids"]
            require(len(ports) == len(set(ports)) == sites, "a spatial station address was lost")
            require(set(station["pulses"]) == {"0", "1"}, "a signed ranging pulse was dropped")
            for direction, pulse in station["pulses"].items():
                require(pulse["terminal_port_ids"] == ports and pulse["launch_port"] == ports[0],
                        "ranging pulse did not use the inertia guide")
                draws = pulse["actual_terminal_A_port_counts"]
                require(pulse["original_starts"] == PILOT_STOPS, "a ranging bank lost original starts")
                total = verify_fates(draws, pulse["terminal_stops"], pulse["original_starts"])
                require(len(draws) == sites and draws[1 if direction == "0" else -1] == total,
                        "calibrating light pulse reached the wrong port")
            clock_ref, ref = verify_bundle(station["reference"], sites, 0, 4)
            require(set(station["cohorts"]) == {"0", "1"}, "a native sector was dropped")
            for sector, cohorts in station["cohorts"].items():
                require(set(map(int, cohorts)) == set(range(9)), "a raw formation count was dropped")
                require(set(cohorts["0"]) == {"status"}, "zero contrast was assigned an inertia")
                for count in range(1, 9):
                    bundle = cohorts[str(count)]
                    clock, inertia = verify_bundle(bundle, sites, int(sector), count)
                    for winding, (lo, hi) in inertia.items():
                        ref_lo, ref_hi = ref[winding]
                        ratio = lo * clock[0] / (ref_hi * clock_ref[1]), hi * clock[1] / (ref_lo * clock_ref[0])
                        interval_matches(bundle["panels"][winding]["ratio_to_fixed_reference_interval_99"],
                                         ratio, "physical inertia ratio changed")
                        extent = bounds_by_k[str(count)][sector]
                        extent[:] = min(extent[0], ratio[0]), max(extent[1], ratio[1])
                        if ratio[1] < THRESHOLD:
                            counts["light"] += 1
                        elif ratio[0] > THRESHOLD:
                            counts["other"] += 1
                        else:
                            counts["unresolved"] += 1
    require(counts == {"light": 192, "other": 192}, "the full-menu light/heavier decision changed")
    require(summary["finite_lightness_gate"] == THRESHOLD and summary["passes_frozen_lightness_gate"] is True,
            "reported summary disagrees with the frozen gate")
    require(summary["light_panels"] == counts["light"] and summary["heavy_panels"] == counts["other"],
            "reported summary disagrees with the complete flight count")
    for sector in ("0", "1"):
        extents = []
        for k, bounds in bounds_by_k.items():
            interval_matches(summary["by_k_and_sector_inertia_ratio_99"][k][sector], bounds[sector],
                             "reported booking extent changed")
            extents.append(bounds[sector])
        extent = min(lo for lo, _ in extents), max(hi for _, hi in extents)
        interval_matches(summary["by_sector_inertia_ratio_99"][sector], extent,
                         "reported full-menu extent changed")
    return counts


def verify_archive(record):
    archive_path = OPENWAVE / "row_22/archive_colour_families/records.json.gz"
    archive_bytes = archive_path.read_bytes()
    archive = json.loads(gzip.decompress(archive_bytes))
    center = archive["excerpts"][0]
    banks = bytes.fromhex(center["banks_hex"])
    require(record["source"] == archive["source"], "archive accession changed")
    require(record["receipt_sha256"] == sha256(archive_bytes).hexdigest(), "archive receipt changed")
    require(record["center_bank_sha256"] == sha256(banks).hexdigest(), "archive bank bytes changed")
    require(record["center_owner"] == center["owner"] and record["center_reported_row"] == center["reported_row"],
            "the center owner changed")
    require(record["stride"] == 33 and record["edge_column"] == 0 and record["edge"] == [0, 1],
            "archived source seam changed")
    require(len(banks) == 33000 and record["first_sweep"] == 1 and record["last_sweep"] == 1000,
            "some original dates were omitted")
    masks = banks[0::33]
    require(record["edge_masks_hex"] == masks.hex() and record["edge_masks_sha256"] == sha256(masks).hexdigest(),
            "an original posting byte was changed")
    counts = [mask.bit_count() for mask in masks]
    census = [counts.count(k) for k in range(9)]
    require(record["raw_negative_counts"] == counts and record["negative_count_histogram"] == census,
            "an archived posting count was changed")
    require(all(census), "an allowed count was missing from the archive")


def verify_booking(record):
    words = [f"{k:08b}" for k in range(256)]
    require(record["word_order"] == words, "the full eight-sign word order changed")
    witnesses = record["independent_witness_counts"]
    require(set(witnesses) == {"AA", "BB", "AB"}, "a source-witness pairing was dropped")
    total = count_total(witnesses["AB"])
    require(total == SOURCE_STOPS, "the crossed witness lost original starts")
    for name in ("AA", "BB"):
        require(count_total(witnesses[name]) == total and witnesses[name][0] == total,
                "a like-stock witness showed an unexpected negative sign")
    bins = [sum(draw for w, draw in zip(words, witnesses["AB"], strict=True) if w.count("1") == k)
            for k in range(9)]
    require(record["raw_negative_count_histogram"] == bins, "ordered signs and negative-count census disagree")
    for k, hits in enumerate(bins):
        probability = math.comb(8, k) / 256
        bounds = event_interval(hits, total)
        contains(bounds, probability, "raw booking counts missed expected bin")
        interval_matches(record["negative_count_intervals_99"][k], bounds, "booking uncertainty changed")
        require(record["negative_count_probabilities"][k] == probability, "booking probabilities changed")


def verify_level_panel(panel, donor, collector, gap):
    counts = panel["counts"]
    total = count_total(counts)
    require(len(counts) == 2 and all(len(table) == 4 and all(len(row) == 4 for row in table) for table in counts),
            "an emission sign or local level was dropped")
    require(total == panel["original_starts"] == SOURCE_STOPS, "a local source start was lost")
    require(panel["cooled_donor_level"] == collector and panel["collector_level"] == donor,
            "the transfer choice used a different specimen")
    joined = sum(table[collector][donor] for table in counts)
    require(panel["unjoined_count"] == total - joined, "local source refusals changed")
    expected = 1 if donor == collector else 0.5
    require(panel["joined_probability"] == expected, "source join probability changed")
    require(panel["ordinary_joined_probability"] == (1 if donor == collector else 0),
            "ordinary distinct-stock delivery produced a transfer")
    require(math.isclose(panel["gap"], (donor - collector) * gap, rel_tol=0, abs_tol=EPSILON),
            "local source energy gap changed")
    interval_matches(panel["joined_99"], event_interval(joined, total), "source join interval changed")
    contains(panel["joined_99"], expected, "source join counts missed the finite law")
    for sign, table in enumerate(counts):
        if donor == collector:
            require(table[collector][donor] == (total if sign == 0 else 0) and sum(map(sum, table)) ==
                    (total if sign == 0 else 0), "cold control changed")
        else:
            require(sum(map(sum, table)) == table[collector][donor] + table[donor][collector],
                    "a distinct-stock branch resolved an unintended level")
            for value in (table[collector][donor], table[donor][collector]):
                contains(event_interval(value, total), 0.25, "a retained sign missed the native transfer probability")


def difference(first, second):
    return first[0] - second[1], first[1] - second[0]


def divided_interval(reading, calibration):
    require(calibration[0] > 0, "clock calibration gave no signed gain")
    divided = [sample / gain for sample in reading for gain in calibration]
    return min(divided), max(divided)


def field_arms(counts, outcomes, label, retained):
    total = count_total(counts)
    require(total == PHASE_STOPS, f"an original current start was lost on {label}")
    require(len(counts) == 32 + 2 * outcomes, f"wrong count width on the {label} receiver")
    continued = [a + b for a, b in zip(counts[32:32 + outcomes], counts[32 + outcomes:], strict=True)]
    kept = count_total(continued)
    contains(event_interval(kept, total), retained, f"wrong source admission on {label}")
    require(kept > 0, f"unresolved effect on {label}")
    return [event_interval(value, kept) for value in continued]


def field_intervals(record, name):
    calibration = record["clock_calibration_counts"]
    require([count_total(bank) for bank in calibration] == [PHASE_STOPS, PHASE_STOPS],
            "a field clock calibration bank lost original starts")
    low, high = [event_interval(bank[1], count_total(bank)) for bank in calibration]
    gain = difference(high, low)
    interval_matches(record["clock_gain_interval"], gain, "native clock gain changed")
    retained = 1 if name == "host" else 0.5
    first, second = [field_arms(bank, 3, name, retained)[1] for bank in record["clock_endpoint_counts"]]
    dark = difference(first, second)
    interval_matches(record["clock_dark_difference_interval"], dark, "raw clock counts and difference disagree")
    forward, backward, _ = field_arms(record["crossing_counts"], 3, name, retained)
    current = difference(forward, backward)
    interval_matches(record["current_interval"], current, "raw crossing counts and difference disagree")
    return divided_interval(dark, gain), current


def integrated_marker_profile():
    # A relative unit placed at receiver 1 stays or advances by 1/60 on
    # each adjacent edge per booking. The common donor cancels linearly.
    visits = [0.0] * 12
    density = visits.copy()
    density[1] = 1
    for _ in range(AGES):
        visits = [a + b for a, b in zip(visits, density, strict=True)]
        updated = density.copy()
        for a, b in CELL_EDGES:
            passage = (density[a] - density[b]) / (2 * len(CELL_EDGES))
            updated[a] -= passage
            updated[b] += passage
        density = updated
    return visits


def verify_field(field, sector, visits):
    scales = AGES / len(CELL_EDGES) / 2, AGES / len(CELL_EDGES)
    require(set(field["raw"]) == {"source", "host", "standard"}, "one reference arm is missing")
    for name in field["raw"]:
        require(set(field["raw"][name]) == {f"{a}/{b}" for a, b in CELL_EDGES},
                "the signed finite current lost a native edge")
    for a, b in CELL_EDGES:
        key = f"{a}/{b}"
        host = field_intervals(field["raw"]["host"][key], "host")
        for name in ("source", "standard"):
            qualified = field_intervals(field["raw"][name][key], name)
            expected = 0 if name == "source" else (1 - 2 * sector) * (visits[a] - visits[b]) / 60
            joined = field["differences"][name][key]
            for raw, blank, scale, field_name in zip(
                    qualified, host, scales, ("clock_voltage_interval", "integrated_current_interval"), strict=True):
                bounds = tuple(scale * value for value in difference(raw, blank))
                interval_matches(joined[field_name], bounds, "raw and reported current comparison disagree")
                contains(bounds, expected, "raw current or local clock missed the finite source forecast")
                if name == "standard" and key == "4/5":
                    require(bounds[0] * bounds[1] > 0, "the independent charge standard was unresolved")
            require(math.isclose(joined["finite_forecast"], expected, rel_tol=0, abs_tol=EPSILON),
                    "finite directed-current forecast changed")
    expected_held = (1 - 2 * sector) * (visits[4] - visits[5]) / 60
    require(math.isclose(field["held_standard_forecast"], expected_held, rel_tol=0, abs_tol=EPSILON),
            "held remote signed standard changed")


def verify_sources(document):
    stations = document["stations"]
    require(len(stations) == 2 and len({s["seed"] for s in stations}) == 2, "source stations must be independent")
    visits = integrated_marker_profile()
    order = [f"{i}/{j}" for i in range(3) for j in range(3)]
    for station in stations:
        require([s["sector"] for s in station["sectors"]] == [0, 1], "a sector was dropped from the source")
        for sector in station["sectors"]:
            verify_booking(sector["bookings"])
            require(len(sector["settings"]) == 5, "a posted contrast was dropped")
            for k, setting in enumerate(sector["settings"]):
                require(setting["posted_squared_contrast"] == k / 2, "posting does not match public eight-shot rule")
                expected_postings = [k] if k < 4 else [4, 5, 6, 7, 8]
                require(setting["raw_negative_counts"] == expected_postings, "a saturated public tape was dropped")
                require(setting["level_panel_order"] == order, "a donor/collector level choice was dropped")
                require(len(setting["joint_source_level_panels"]) == 9, "a source control panel was dropped")
                gap = golden_gap(sector["sector"], k)
                for index, panel in enumerate(setting["joint_source_level_panels"]):
                    verify_level_panel(panel, *divmod(index, 3), gap)
                phase = setting["standing_gap"]
                bounds = ramsey_interval(phase["phase_counts"], SOURCE_FAMILY, orientation=1)
                interval_matches(phase["gap_interval"], bounds, "local standing phase changed")
                contains(bounds, gap, "local standing count missed the inferred golden gap")
                require(bool(k) == (bounds[0] > 0), "stationary reading lost its zero/positive distinction")
                require(setting["guide_admission_probability"] == (0.5 if k else 0),
                        "transport selection used a different source event")
                if k:
                    verify_field(setting["finite_Coulomb_comparisons"], sector["sector"], visits)
                else:
                    require(setting["finite_Coulomb_comparisons"] is None,
                            "zero-booking transfers were counted as positive-energy emissions")


def read_receipt(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, nargs="?", default=HERE / "records.json.gz")
    payload = read_receipt(parser.parse_args().receipt)
    require(payload["schema"] == "oph.mv.formation_enrollment_decay.v1", "wrong evidence schema")
    require(payload["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "record belongs to a different experiment design")
    verify_archive(payload["archive"])
    verify_sources(payload["source"])
    counts = verify_labs(payload["labs"], payload["summary"])
    print(f"Independently verified {counts['light']} light and {counts['other']} above-bound inertia panels.")


if __name__ == "__main__":
    main()
