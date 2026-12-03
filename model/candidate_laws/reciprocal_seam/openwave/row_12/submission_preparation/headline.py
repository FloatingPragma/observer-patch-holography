"""Independently reconstruct the Row 12 prepared electric turn from simulated readings."""

import argparse
from cmath import exp
from copy import deepcopy
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
import json
from math import fsum, log, prod, sqrt, tau
from pathlib import Path


HERE = Path(__file__).resolve().parent
DIGESTS = {
    "electric-endpoint.json": "fb9ea46c6f51fb2e41bbafe86af0b1eccd04b71811796033f73c02c79785f575",
    "calibration-and-chart.json": "23e8fdfcf11294febfe5e28404d58e48e591859e7598a59940a1653bc550880a",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_receipt(directory, name):
    raw = (directory / name).read_bytes()
    require(sha256(raw).hexdigest() == DIGESTS[name], f"Digest mismatch for {name}")
    return json.loads(raw)


def edge(a, b):
    return (a, b) if a < b else (b, a)


def signed(field, a, b):
    return field[edge(a, b)] * (1 if a < b else -1)


def add_flux(field, a, b, amount):
    field[edge(a, b)] += amount * (1 if a < b else -1)


def chart(receipt, setup):
    geometry = setup["chart"]
    cells = geometry["cells"]
    offsets = [cell["offset"] for cell in cells]
    require(offsets == receipt["cell_offsets"], "Owner chart changed")
    edges = {edge(12 * i + a, 12 * i + b) for i in range(len(cells)) for a, b in geometry["internal_edges"]}
    for i, a, j, b in geometry["gateways"]:
        require(a in cells[i]["mouths"] and b in cells[j]["mouths"], "Unenrolled gateway")
        edges.add(edge(12 * i + a, 12 * j + b))
    require(len(geometry["internal_edges"]) == 30 and len(edges) == 309, "Incomplete radius-two port chart")
    source, partner = (offsets.index(receipt[k]) for k in ("source_offset", "reference_offset"))
    birth = setup["preparation"]["original_birth"]
    require(
        [offsets[source], offsets[partner]] == [birth["source_offset"], birth["partner_offset"]],
        "Source and reference disagree with the original booking",
    )
    require(
        receipt["archived_gateway_receipt"] == [offsets[source], offsets[partner], 18, 24, 1],
        "Original signed collar receipt changed",
    )
    require(receipt["target_ports"] == geometry["eligible_source_ports"][:2], "Target aperture changed")
    regions = {name: set(ports) for name, ports in receipt["region_ports"].items()}

    def owned(cell):
        return set(range(12 * cell, 12 * cell + 12))

    require(
        regions["source_owner"] == owned(source)
        and regions["partner_owner"] == owned(partner)
        and regions["both_owners"] == owned(source) | owned(partner),
        "Wrong enclosure",
    )
    require(
        regions["colour_ports"] < regions["enlarged_colour_ports"] < owned(source)
        and set(receipt["target_ports"]) <= regions["colour_ports"],
        "Wrong inner cut",
    )
    require(
        owned(source) < regions["deformed_owner_cut"]
        and not regions["deformed_owner_cut"] & owned(partner)
        and not regions["bypass"] & (owned(source) | owned(partner)),
        "Wrong deformation or bypass",
    )
    polygons = receipt["oriented_archive_polygons"]
    incident = {}
    for index, face in enumerate(polygons):
        require(len(set(face)) == len(face) >= 3, "Degenerate archived polygon")
        for a, b in zip(face, face[1:] + face[:1]):
            require((a, b) not in incident, "Inconsistent polygon orientation")
            incident[a, b] = index
    boundaries = {}
    for name, region in regions.items():
        crossing = {(a, b) if a in region else (b, a) for a, b in edges if (a in region) != (b in region)}
        if name in receipt["ordered_owner_rims"]:
            walk = receipt["ordered_owner_rims"][name]
            require(len({row[0] for row in walk}) == len(walk) == len(crossing), "Rim length changed")
            for (start, end, a, b), (following, *_) in zip(walk, walk[1:] + walk[:1]):
                x, y = offsets[a // 12], offsets[b // 12]
                require(
                    end == following and (incident.get((y, x)), incident.get((x, y))) == (start, end),
                    "Seam does not cross successive polygons on the closed rim",
                )
            ordered = [(a, b) for _, _, a, b in walk]
        else:
            ordered = sorted(crossing)
        require(set(ordered) == crossing, "Ordered rim differs from the chart boundary")
        boundaries[name] = ordered
    require(
        set(receipt["ordered_owner_rims"]) == set(regions) - {"colour_ports", "enlarged_colour_ports"},
        "Missing owner perimeter",
    )
    return edges, regions, boundaries


def flux_history(receipt, setup, edges, regions, first_colours=(1, 2)):
    rules = setup["preparation"]
    q = rules["source_charge_codes_in_thirds"]
    require(
        q == [0, 1, 1, 1, 0, -3, -3]
        and rules["quiet_repair_current"] == 0
        and rules["booked_exchange_amplitude"] == 1,
        "Stock calibration or booked rule differs",
    )
    field = dict.fromkeys(edges, F(0))
    blank = field.copy()
    colours = receipt["neutral_reference_colours"]
    lower = receipt["neutral_reference_lower_weak"]
    stocks = dict(zip(colours, (*first_colours, 3), strict=True))
    stocks[lower] = 5
    require(
        len(stocks) == 4 and set(stocks) <= regions["partner_owner"],
        "Reference is not a local four-stock bundle",
    )
    for p in colours:
        add_flux(field, p, lower, 1)
    initial_stocks = stocks.copy()

    def balance():
        sums = [F(0)] * (12 * len(setup["chart"]["cells"]))
        for (a, b), value in field.items():
            sums[a] += value
            sums[b] -= value
        require(
            all(s == q[stocks.get(p, 0)] for p, s in enumerate(sums)),
            "Local Gauss comparison differs from calibrated material charge",
        )

    def transfer(path):
        for a, b in pairwise(path):
            left, right = stocks.get(a, 0), stocks.get(b, 0)
            require(edge(a, b) in edges and left in (1, 2) and right == 0, "Invalid booked route")
            add_flux(field, a, b, q[right] - q[left])
            stocks[a], stocks[b] = right, left
            balance()

    balance()
    history = {"before_separation": field.copy(), "blank": blank, "decoupled_final": field.copy()}
    paths = receipt["booked_routes"]
    require(
        [p[0] for p in paths] == colours[:2] and [p[-1] for p in paths] == receipt["target_ports"],
        "The scheduled carriers miss the named ports",
    )
    for path, stage in zip(paths, ("after_first_colour", "after_antisymmetric_pair"), strict=True):
        transfer(path)
        history[stage] = field.copy()
    require(tuple(stocks[p] for p in receipt["target_ports"]) == first_colours, "Wrong delivered label order")
    heat = F(rules["curl_step"])
    require(heat == F(1, 3) and rules["initial_face_register"] == 0, "Wrong face step or reference")
    faces = [
        f
        for f in combinations(sorted(regions["source_owner"]), 3)
        if all(edge(a, b) in edges for a, b in combinations(f, 2))
    ]
    require(len(faces) == 20, "Incomplete source face chart")
    # The face kicks use the pre-kick field. Add the resulting circulations
    # on all oriented boundaries to an independent copy of that field.
    post = field.copy()
    for a, b, c in faces:
        cycle = [(a, b), (b, c), (c, a)]
        increment = -(heat**2) * sum(signed(field, x, y) for x, y in cycle)
        for x, y in cycle:
            add_flux(post, x, y, increment)
    history["after_native_curl"] = post
    for path in reversed(paths):
        transfer(path[::-1])
    require(
        field == history["before_separation"] and {p: s for p, s in stocks.items() if s} == initial_stocks,
        "Inverse bookings failed to restore every stock and seam",
    )
    return history


def read_cuts(receipt, setup, history, boundaries):
    settings = setup["charge_calibration"]
    scale = F(setup["preparation"]["electric_units_per_third"])
    require(scale == F(1, 3), "Wrong electric unit")
    summaries = {}
    for stage, field in history.items():
        report = receipt[stage]
        require(set(report) == set(boundaries), "Missing measured enclosure")
        summaries[stage] = {}
        for name, crossing in boundaries.items():
            r = report[name]
            copies = r["outward_inward_thirds"]
            require([(a, b) for a, b, _, _ in copies] == crossing, "Missing or reordered reciprocal seam")
            total = F(0)
            phases = []
            digital = stage != "after_native_curl" or name in receipt["ordered_owner_rims"]
            require(
                r["reader"] == ("digital port_record" if digital else "exact native flux register"),
                "Unregistered seam instrument",
            )
            for a, b, x, y in copies:
                out, back = F(x), F(y)
                require(
                    out == -back == signed(field, a, b),
                    "Paired readings disagree with the independent flux history",
                )
                if digital:
                    m = out * settings["digital_setting_per_field_third"]
                    require(
                        m.denominator == 1 and abs(m) < settings["no_wrap_pointer_modulus"] // 2,
                        "Seam lies outside the digital pointer calibration",
                    )
                total += out * scale
                phases.append(exp(1j * tau * float(out * scale)))
            phase = prod(phases)
            require(
                F(r["signed_turns"]) == total
                and F(r["turn_modulo_one"]) == total % 1
                and abs(phase - complex(*r["phase_product_XY"])) < 2e-12,
                "Incorrect turn or phase summary",
            )
            summaries[stage][name] = str(total)
    for stage in ("blank", "before_separation", "decoupled_final"):
        require(
            set(summaries[stage].values()) == {"0"}, "Blank, reference or disconnected control has a source"
        )
    expected = dict.fromkeys(boundaries, "2/3")
    expected.update(partner_owner="-2/3", both_owners="0", bypass="0")
    require(
        summaries["after_first_colour"]["source_owner"] == "1/3"
        and summaries["after_antisymmetric_pair"] == summaries["after_native_curl"] == expected,
        "Localized signed charge or neutral controls failed",
    )
    require(
        history["after_native_curl"] != history["after_antisymmetric_pair"],
        "Circulation did not redistribute flux",
    )
    return summaries


def calibration(setup):
    c = setup["charge_calibration"]
    weights = list(map(float.fromhex, c["signed_weights_hex"]))
    generators = c["generators_sparse"]
    require(len(weights) == len(generators) == 12, "Signed pointer needs twelve weights")
    target = list(map(F, c["target_diagonal"]))
    require(target == [F(1, 3)] * 3 + [F(0), F(-1)], "Wrong calibrated unit")
    measured = [[0j] * 5 for _ in range(5)]
    for w, g in zip(weights, generators):
        for i, j, x, y in g:
            measured[i][j] += w * complex(float.fromhex(x), float.fromhex(y))
    require(
        all(
            abs(measured[i][j] - (float(target[i]) if i == j else 0)) < 1e-12
            for i in range(5)
            for j in range(5)
        ),
        "Signed weights fail the full five-label charge calibration",
    )
    return weights, c


def compare_meter(record, shots, weights, settings, rim, amplitudes=None):
    counts = record["signed_pointer_plus_by_port"]
    xy_counts = record["colour_centre_plus_XY"]
    (odd,) = record["colour_pair_antisymmetric_clicks"]
    require(
        shots == 262144
        and len(counts) == 12
        and len(xy_counts) == 2
        and all(isinstance(v, int) and 0 <= v <= shots for v in [*counts, *xy_counts, odd]),
        "Invalid shot totals",
    )
    sine = float.fromhex(settings["sine_of_pulse_angle_hex"])
    family = settings["charge_and_centre_family_size"]
    alpha = F(settings["family_error"])
    require(
        family == 196 and alpha == F(1, 100) and abs(sine - 0.5) < 1e-15, "Confidence calibration changed"
    )
    threshold = sqrt(2 * log(2 * family / float(alpha)) / shots)
    charge = 2 * fsum(w * (2 * k / shots - 1) for w, k in zip(weights, counts)) / sine
    radius = 2 * threshold * sqrt(fsum(w * w for w in weights)) / sine
    xy = [2 * n / shots - 1 for n in xy_counts]
    xy_radius = threshold + 2 * float.fromhex(settings["colour_centre_compilation_error_hex"])
    for key, value in [
        ("measured_charge", charge),
        ("charge_simultaneous_99_radius", radius),
        ("centre_simultaneous_99_radius_including_compilation", xy_radius),
    ]:
        require(
            abs(value - record[key]) <= 5.01e-10,
            "Published detector summary differs from raw counts or calibration",
        )
    require(
        all(abs(x - y) <= 5.01e-10 for x, y in zip(xy, record["independent_colour_centre_XY"], strict=True)),
        "Centre differs from its two observed counts",
    )
    phase = exp(1j * tau * float(rim))
    require(
        abs(float(rim) - charge) <= radius
        and max(abs(xy[0] - phase.real), abs(xy[1] - phase.imag)) <= xy_radius,
        "The calibrated meter disagrees with the enclosing turn",
    )
    measured_swap = 1 - 2 * F(odd, shots)
    casimir = F(7, 3) + measured_swap
    if amplitudes is not None:
        coeff = {tuple(word): F(a) for word, a in amplitudes}
        require(set(coeff) == {(0, 1), (1, 0)}, "Unexpected delivered labels")
        norm = sum(a * a for a in coeff.values())
        p = sum((a - coeff[k[::-1]]) ** 2 for k, a in coeff.items()) / (4 * norm)
        require(p in (0, 1) and F(odd, shots) == p, "Clicks disagree with the delivered swap projection")
    if "measured_C2_from_swaps" in record:
        require(
            abs(float(casimir) - record["measured_C2_from_swaps"]) <= 5.01e-10,
            "Casimir differs from raw swaps",
        )
    return {
        "charge": round(charge, 9),
        "simultaneous_99_radius": round(radius, 9),
        "interval": [round(charge - radius, 9), round(charge + radius, 9)],
        "centre_XY": [round(v, 9) for v in xy],
        "centre_99_radius": round(xy_radius, 9),
        "odd_swaps": odd,
        "shots_per_setting": shots,
        "casimir": str(casimir),
    }


def reconstruct(receipt, setup):
    digests = setup["source_sha256"]
    require(
        digests["model/candidate_laws/reciprocal_seam/electric.py"] == receipt["electrical_rule_sha256"]
        and digests["model/candidate_laws/reciprocal_seam/particles/standard_model/quark-channels.json"]
        == receipt["quark_records_sha256"],
        "Incompatible electrical history or archival meter",
    )
    edges, regions, boundaries = chart(receipt, setup)
    history = flux_history(receipt, setup, edges, regions)
    require(
        history == flux_history(receipt, setup, edges, regions, first_colours=(2, 1)),
        "Exchanging the colour labels changes the electric field recorded on the routes",
    )
    summaries = read_cuts(receipt, setup, history, boundaries)
    weights, settings = calibration(setup)
    rim = F(summaries["after_antisymmetric_pair"]["source_owner"])
    meters = {}
    for name, row in (
        ("archived_held_pair", setup["archived_pair_meter"]),
        ("fresh_delivered_pair", receipt["fresh_delivered_pair"]),
        ("symmetric_control", receipt["symmetric_delivered_pair_control"]),
    ):
        raw = row.get("readings", row)
        meters[name] = compare_meter(
            raw,
            row["shots_per_setting"],
            weights,
            settings,
            rim,
            row.get("booked_endpoint_label_amplitudes_in_units_of_inverse_sqrt_two"),
        )
        if name == "archived_held_pair":
            for key, value in receipt[name].items():
                require(raw[key] == value, "Archival source and cited summary disagree")
        else:
            require(
                str(F(meters[name]["odd_swaps"], row["shots_per_setting"]))
                == row["odd_swap_probability_from_delivered_amplitudes"]
                and meters[name]["casimir"] == row["casimir_from_delivered_amplitudes"],
                "Projector certificate differs",
            )
    require(
        meters["fresh_delivered_pair"]["casimir"] == "4/3"
        and meters["symmetric_control"]["casimir"] == "10/3",
        "Exchange detector did not distinguish the two fillings",
    )
    source = boundaries["source_owner"]
    final = history["after_antisymmetric_pair"]
    crossed = [[a, b, str(signed(final, a, b) / 3)] for a, b in source]
    require([v for _, _, v in crossed] == ["0", "0", "2/3"], "Expected a single active gateway on this chart")
    phase = prod(exp(1j * tau * float(F(v))) for _, _, v in crossed)
    return {
        "source_offset": receipt["source_offset"],
        "reference_offset": receipt["reference_offset"],
        "outward_ordered_seam_turns": crossed,
        "source_phase_XY": [round(phase.real, 12), round(phase.imag, 12)],
        "cut_charge_in_e": summaries,
        "meters": meters,
    }


def mutation_test(receipt, setup):
    def preserve_source_sum(row, _):
        # Move one third between two seams in both reciprocal copies.
        # The total, orientation and every quoted phase remain intact.
        copies = row["after_antisymmetric_pair"]["source_owner"]["outward_inward_thirds"]
        copies[0][2:] = ["1", "-1"]
        copies[-1][2:] = ["1", "-1"]

    cases = [
        (
            "reciprocal sign",
            lambda r, s: r["after_antisymmetric_pair"]["source_owner"]["outward_inward_thirds"][
                -1
            ].__setitem__(3, "2"),
        ),
        (
            "missing cut seam",
            lambda r, s: r["after_antisymmetric_pair"]["deformed_owner_cut"]["outward_inward_thirds"].pop(),
        ),
        ("flux relocation preserving the reported turn", preserve_source_sum),
        ("spatial rim orientation", lambda r, s: r["ordered_owner_rims"]["source_owner"][0].reverse()),
        (
            "circulation register",
            lambda r, s: r["after_native_curl"]["colour_ports"]["outward_inward_thirds"][0].__setitem__(
                2, "1"
            ),
        ),
        (
            "signed charge count",
            lambda r, s: r["fresh_delivered_pair"]["readings"]["signed_pointer_plus_by_port"].__setitem__(
                0, 0
            ),
        ),
        (
            "symmetric swap count",
            lambda r, s: r["symmetric_delivered_pair_control"][
                "colour_pair_antisymmetric_clicks"
            ].__setitem__(0, 262144),
        ),
        (
            "signed calibration",
            lambda r, s: s["charge_calibration"]["signed_weights_hex"].__setitem__(0, "0x0p+0"),
        ),
    ]
    rejected = []
    for name, alter in cases:
        modified, modified_setup = deepcopy(receipt), deepcopy(setup)
        alter(modified, modified_setup)
        try:
            reconstruct(modified, modified_setup)
        except ValueError:
            rejected.append(name)
        else:
            raise ValueError(f"Accepted altered evidence: {name}")
    return rejected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=HERE / "data")
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Challenge the reconstruction with altered readings, after authenticating both receipts.",
    )
    args = parser.parse_args()
    recorded = read_receipt(args.inputs, "electric-endpoint.json")
    setup = read_receipt(args.inputs, "calibration-and-chart.json")
    answer = reconstruct(recorded, setup)
    if args.self_test:
        answer = {"rejected_mutations": mutation_test(recorded, setup)}
    print(json.dumps(answer, indent=2))
