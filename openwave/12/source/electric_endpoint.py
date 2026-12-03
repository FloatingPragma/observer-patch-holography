"""Separate a supplied antisymmetric colour pair using booked electric exchanges."""

import argparse
from collections import deque
from cmath import exp
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, pairwise
import json
from math import prod, sin, tau
from pathlib import Path
import numpy as np

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...particles.standard_model import quark_channels
from ..row_01.collider_field import fixtures
from ..row_01.closed_cut.native import port_record
from ..row_26.level13_material_probe import graph


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "electric-endpoint.json"
PORTS = 12
DETECTOR_SEED = 2026120312
SYMMETRIC_DETECTOR_SEED = 2026120313


def cell_ports(cell):
    return set(range(PORTS * cell, PORTS * (cell + 1)))


def route(adjacency, start, stop, allowed):
    previous = {start: None}
    queue = deque([start])
    while queue:
        port = queue.popleft()
        if port == stop:
            path = [port]
            while previous[path[-1]] is not None:
                path.append(previous[path[-1]])
            return path[::-1]
        for neighbour in sorted(adjacency[port]):
            if neighbour in allowed and neighbour not in previous:
                previous[neighbour] = port
                queue.append(neighbour)
    raise ValueError("No eligible route")


def ordered_owner_rims(archive, cell_offsets, regions, edges):
    # The two native polygons incident on a gateway are the endpoints
    # of the dual edge that crosses it. Follow right polygon to left.
    polygons = [r["station_offsets"] for r in archive["source_faces"]]
    polygons.extend(r["added_face_offsets"] for r in archive["one_face_enlargements"])
    incident = {}
    for index, face in enumerate(polygons):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            assert (a, b) not in incident
            incident[a, b] = index
    rims = {}
    for name, region in regions.items():
        if name.endswith("ports"):
            continue
        successors = {}
        for a, b in edges:
            if (a in region) == (b in region):
                continue
            inner, outer = (a, b) if a in region else (b, a)
            x, y = cell_offsets[inner // PORTS], cell_offsets[outer // PORTS]
            start, stop = incident[y, x], incident[x, y]
            assert start not in successors
            successors[start] = (stop, inner, outer)
        first = current = min(successors)
        rim = []
        for _ in range(len(successors)):
            stop, inner, outer = successors[current]
            rim.append([current, stop, inner, outer])
            current = stop
        assert current == first and len({r[0] for r in rim}) == len(successors)
        rims[name] = rim
    return polygons, rims


def read_cuts(field, regions, rims, *, after_curl=False):
    readings = {}
    for name, region in regions.items():
        copies = []
        cut = {(a, b) for a, b, _ in field.boundary(region)}
        crossing = (
            [(a, b) for _, _, a, b in rims[name]] if name in rims else sorted(cut)
        )
        assert len(crossing) == len(cut) and set(crossing) == cut
        # Fractional post-curl values on the two interior port cuts fall
        # between pointer settings. The outer physical rims still fit.
        use_pointer = not after_curl or name in rims
        for a, b in crossing:
            outward, inward = field.read(a, b), field.read(b, a)
            if use_pointer:
                outward, inward = port_record(outward), port_record(inward)
            if outward != -inward:
                raise ValueError("Reciprocal copies disagree")
            copies.append([a, b, str(outward), str(inward)])
        charge = sum((Fraction(item[2]) for item in copies), Fraction()) / 3
        if 3 * charge != field.enclosed(region):
            raise ValueError("Independent seam sum differs from the native cut")
        phase = prod(exp(1j * tau * float(Fraction(c[2]) / 3)) for c in copies)
        assert abs(phase - exp(1j * tau * float(charge % 1))) < 1e-12
        readings[name] = {
            "outward_inward_thirds": copies,
            "signed_turns": str(charge),
            "turn_modulo_one": str(charge % 1),
            "phase_product_XY": [round(phase.real, 12), round(phase.imag, 12)],
            "reader": "digital port_record"
            if use_pointer
            else "exact native flux register",
        }
    return readings


def balance(field, stocks):
    return all(
        value == CHARGE_THIRDS[stocks.get(port, 0)]
        for port, value in field.divergence().items()
    )


def exchange_reading(amplitudes):
    # The delivered coefficients have a common normalization. Applying
    # (I - Swap)/2 and dividing its squared norm by the input norm cancels it.
    norm_squared = sum(a * a for a in amplitudes.values())
    odd_squared = sum(
        (a - amplitudes[word[::-1]]) ** 2 for word, a in amplitudes.items()
    )
    p_odd = Fraction(odd_squared, 4 * norm_squared)
    mean_swap = 1 - 2 * p_odd
    c2 = 2 * Fraction(4, 3) + mean_swap - Fraction(1, 3)
    return p_odd, mean_swap, c2


def pair_pointers(amplitudes, gates, central):
    # The charge meter samples a uniformly chosen occupied site. The
    # colour-centre meter acts on both ports of a fresh prepared pair.
    psi = np.zeros((5, 5), dtype=complex)
    for word, amplitude in amplitudes.items():
        psi[word] = amplitude
    norm_squared = np.vdot(psi, psi).real
    local = (psi @ psi.conj().T + psi.T @ psi.conj()) / (2 * norm_squared)
    plus_probability = (1 + np.trace(gates @ local, axis1=1, axis2=2).imag) / 2
    centre = np.vdot(psi, central @ psi @ central.T) / norm_squared
    return plus_probability, centre


def run():
    panel = json.loads(quark_channels.OUT.read_bytes())
    (specimen,) = (f for f in panel["fixtures"] if f["board"] == "l202")
    identity, chart = next(
        (i, f)
        for i, f in fixtures()
        if i["board"] == "l202" and i["birth"] == specimen["birth"]
    )
    archived = json.loads((HERE / "source-contours.json").read_bytes())
    assert archived["footprint_and_archived_booking"] == identity["birth"]
    assert (
        archived["held_stock_record_sha256"]
        == sha256(quark_channels.OUT.read_bytes()).hexdigest()
    )
    adjacency = graph(chart, radius=2)
    edges = [
        (a, b) for a, neighbours in enumerate(adjacency) for b in neighbours if a < b
    ]
    partner = chart["partner_index"]
    source_ports, partner_ports = cell_ports(0), cell_ports(partner)
    mouth = chart["source_gateway"]
    other_mouth = PORTS * partner + chart["partner_gateway"]
    assert other_mouth in adjacency[mouth]
    owner, neighbour = (chart["cells"][i]["offset"] for i in (0, partner))
    (joined,) = (
        row
        for row in archived["edge_receipts"]
        if row[:2] == sorted((owner, neighbour))
    )
    assert joined[-1] in (-1, 1)  # Both observers enrolled on the archived gateway.

    # The archive lists labels and eligible ports. The replay puts the two
    # labels on the first two eligible ports of the same physical aperture.
    targets = specimen["available_interior_ports"][:2]
    assert all(
        p in source_ports and p not in chart["cells"][0]["mouths"] for p in targets
    )
    eligible = partner_ports - {
        PORTS * partner + p for p in chart["cells"][partner]["mouths"]
    }
    lower = next(
        p for p in sorted(eligible) if len(eligible.intersection(adjacency[p])) >= 3
    )
    colours = sorted(eligible.intersection(adjacency[lower]))[:3]
    # A neutral four-stock reference lies entirely at the partner. Each +e/3
    # is balanced against the shared lower-weak stock on a local partner link.
    initial_flux = {(p, lower): 1 for p in colours}
    allowed = source_ports | partner_ports
    occupied = {lower, *colours}
    schedules = []
    for src, dst in zip(colours[:2], targets, strict=True):
        path = route(adjacency, src, dst, allowed - (occupied - {src}))
        assert (other_mouth, mouth) in list(pairwise(path))
        schedules.append(path)
        occupied.remove(src)
        occupied.add(dst)

    neighbours = sorted(
        {b // PORTS for p in source_ports for b in adjacency[p]} - {0, partner}
    )
    extra, bypass = neighbours
    base = set(
        route(adjacency, *targets, source_ports - set(chart["cells"][0]["mouths"]))
    )
    extra_port = min(
        {b for a in base for b in adjacency[a]}
        - base
        - set(chart["cells"][0]["mouths"])
    )
    regions = {
        "colour_ports": base,
        "enlarged_colour_ports": base | {extra_port},
        "source_owner": source_ports,
        "deformed_owner_cut": source_ports | cell_ports(extra),
        "partner_owner": partner_ports,
        "both_owners": allowed,
        "bypass": cell_ports(bypass),
    }
    # Every owner on a measured cut has all three exterior gateways in
    # this chart. The base and enlarged owner regions are respectively one
    # sphere triangle and two edge-sharing triangles with a closed perimeter.
    for c in (0, partner, extra, bypass):
        assert sum(b // PORTS != c for p in cell_ports(c) for b in adjacency[p]) == 3
    cell_offsets = [c["offset"] for c in chart["cells"] if c["ring"] <= 2]
    polygons, rims = ordered_owner_rims(archived, cell_offsets, regions, edges)
    faces = [
        face
        for face in combinations(sorted(source_ports), 3)
        if all(v in adjacency[u] for u, v in combinations(face, 2))
    ]
    assert len(faces) == 20

    def arm(first_colours, relative_amplitude, coupled=True):
        field = ElectricField(edges, initial_flux, faces=faces)
        material = dict(zip(colours, (*first_colours, 3), strict=True))
        material[lower] = 5
        incoming = material.copy()
        initial_readings = [field.read(*edge) for edge in edges]
        assert balance(field, material)
        stages = [read_cuts(field, regions, rims)]
        for itinerary in schedules:
            for a, b in pairwise(itinerary):
                left, right = material.get(a, 0), material.get(b, 0)
                exchange = swap_term(left, right, field.read(a, b))
                relative_amplitude *= exchange.amplitude
                assert exchange.amplitude == 1 and right == 0
                if coupled:
                    field.apply_term(a, b, exchange)
                material[a], material[b] = exchange.left, exchange.right
                if coupled and not balance(field, material):
                    raise ValueError("A material transfer broke local Gauss balance")
            stages.append(read_cuts(field, regions, rims))
        delivered = tuple(material[p] - 1 for p in targets)
        assert tuple(material[p] for p in targets) == first_colours
        # An idle primary repair at the occupied port restores its stock.
        a = targets[0]
        b = next(p for p in sorted(adjacency[a]) if not material.get(p, 0))
        (quiet,) = repair_terms(material[a], 0, field.read(a, b))
        field.apply_term(a, b, quiet)
        assert read_cuts(field, regions, rims) == stages[-1]
        before = [field.read(*edge) for edge in edges]
        field.step()
        curl = read_cuts(field, regions, rims, after_curl=True)
        if coupled:
            assert balance(field, material)
            assert (
                curl["colour_ports"]["outward_inward_thirds"]
                != stages[-1]["colour_ports"]["outward_inward_thirds"]
            )
        assert all(
            curl[k]["signed_turns"] == stages[-1][k]["signed_turns"] for k in regions
        )
        field.step(inverse=True)
        assert [field.read(*edge) for edge in edges] == before
        if coupled:
            for itinerary in reversed(schedules):
                for a, b in pairwise(reversed(itinerary)):
                    term = swap_term(material[a], material[b], field.read(a, b))
                    field.apply_term(a, b, term)
                    material[a], material[b] = term.left, term.right
                    assert balance(field, material)
            assert {p: stock for p, stock in material.items() if stock} == incoming
            assert [field.read(*edge) for edge in edges] == initial_readings
            assert read_cuts(field, regions, rims) == stages[0]
        return stages, curl, before, (delivered, relative_amplitude)

    stages, curl, field_rg, rg = arm((1, 2), +1)
    stages_gr, curl_gr, field_gr, gr = arm((2, 1), -1)
    # Both ordered terms of (|red,green> - |green,red>)/sqrt(2)
    # acquire the identical sharp field, with amplitudes unchanged.
    assert (stages_gr, curl_gr, field_gr) == (stages, curl, field_rg)
    amplitudes = dict((rg, gr))
    assert len(amplitudes) == 2 and all(
        amplitudes[key[::-1]] == -value for key, value in amplitudes.items()
    )
    selected = min(amplitudes)
    assert selected == tuple(sorted(selected))
    gates, weights, central, error = quark_channels.sheet()
    delivered_meter = quark_channels.signals(
        selected, gates, weights, central, error, np.random.default_rng(DETECTOR_SEED)
    )
    assert delivered_meter["colour_pair_antisymmetric_clicks"] == [quark_channels.SHOTS]
    odd, mean_swap, casimir = exchange_reading(amplitudes)
    assert odd == 1 and delivered_meter["measured_C2_from_swaps"] == round(
        float(casimir), 9
    )

    # Repeat the identical bookings with the relative sign reversed. The
    # field and cuts are identical even though the swap projector differs.
    sym_stages, sym_curl, sym_field, gr_even = arm((2, 1), +1)
    assert (sym_stages, sym_curl, sym_field) == (stages, curl, field_rg)
    symmetric = dict((rg, gr_even))
    sym_odd, sym_swap, sym_casimir = exchange_reading(symmetric)
    assert sym_odd == 0 and sym_casimir == Fraction(10, 3)
    charge_pointer, _ = pair_pointers(amplitudes, gates, central)
    sym_charge_pointer, sym_centre = pair_pointers(symmetric, gates, central)
    assert np.array_equal(charge_pointer, sym_charge_pointer)
    sym_rng = np.random.default_rng(SYMMETRIC_DETECTOR_SEED)
    sym_signed = sym_rng.binomial(quark_channels.SHOTS, sym_charge_pointer)
    sym_charge = float(
        2
        * weights
        @ (2 * sym_signed / quark_channels.SHOTS - 1)
        / sin(quark_channels.ANGLE)
    )
    sym_xy_counts = sym_rng.binomial(
        quark_channels.SHOTS,
        np.clip((1 + np.array([sym_centre.real, sym_centre.imag])) / 2, 0, 1),
    )
    sym_xy = 2 * sym_xy_counts / quark_channels.SHOTS - 1
    sym_odd_count = int(sym_rng.binomial(quark_channels.SHOTS, float(sym_odd)))
    decoupled, _, _, _ = arm((1, 2), +1, coupled=False)
    blank = read_cuts(ElectricField(edges), regions, rims)
    for name in regions:
        assert all(s[name]["signed_turns"] == "0" for s in decoupled)
        assert blank[name]["signed_turns"] == "0"
        assert stages[0][name]["signed_turns"] == "0"
        assert all(
            Fraction(c[2]) == 0 for c in stages[0][name]["outward_inward_thirds"]
        )
    expected = dict.fromkeys(regions, "2/3")
    expected.update(partner_owner="-2/3", both_owners="0", bypass="0")
    assert {k: r["signed_turns"] for k, r in stages[-1].items()} == expected
    assert stages[1]["source_owner"]["signed_turns"] == "1/3"
    gateway = [
        c for c in stages[2]["source_owner"]["outward_inward_thirds"] if Fraction(c[2])
    ]
    assert gateway == [[mouth, other_mouth, "2", "-2"]]
    centre = np.array(delivered_meter["independent_colour_centre_XY"])
    cut_charge = Fraction(stages[2]["source_owner"]["signed_turns"])
    assert (
        abs(float(cut_charge) - delivered_meter["measured_charge"])
        < delivered_meter["charge_simultaneous_99_radius"]
    )
    assert (
        abs(float(cut_charge) - sym_charge)
        < delivered_meter["charge_simultaneous_99_radius"]
    )
    phase = np.array(stages[2]["source_owner"]["phase_product_XY"])
    assert (
        max(abs(centre - phase))
        < delivered_meter["centre_simultaneous_99_radius_including_compilation"]
    )
    assert (
        max(abs(sym_xy - phase))
        < delivered_meter["centre_simultaneous_99_radius_including_compilation"]
    )

    (measured,) = (r for r in specimen["fillings"] if r["occupied_labels"] == [0, 1])
    return {
        "source_offset": owner,
        "reference_offset": neighbour,
        "archived_gateway_receipt": joined,
        "quark_records_sha256": archived["held_stock_record_sha256"],
        "electrical_rule_sha256": sha256(
            (HERE.parents[1] / "electric.py").read_bytes()
        ).hexdigest(),
        "port_index": "12 times fixture cell index plus local port",
        "cell_offsets": cell_offsets,
        "oriented_archive_polygons": polygons,
        "ordered_owner_rims_columns": [
            "from_polygon_index",
            "to_polygon_index",
            "inner_port",
            "outer_port",
        ],
        "ordered_owner_rims": rims,
        "archived_held_pair": {
            k: measured[k]
            for k in (
                "occupied_labels",
                "measured_charge",
                "charge_simultaneous_99_radius",
                "independent_colour_centre_XY",
                "measured_C2_from_swaps",
            )
        },
        "fresh_delivered_pair": {
            "seed": DETECTOR_SEED,
            "shots_per_setting": quark_channels.SHOTS,
            "booked_endpoint_label_amplitudes_in_units_of_inverse_sqrt_two": [
                [list(k), v] for k, v in amplitudes.items()
            ],
            "swap_eigenvalue": int(mean_swap),
            "odd_swap_probability_from_delivered_amplitudes": str(odd),
            "casimir_from_delivered_amplitudes": str(casimir),
            "compiled_centre_operator_error": round(float(error), 12),
            "readings": delivered_meter,
        },
        "symmetric_delivered_pair_control": {
            "seed": SYMMETRIC_DETECTOR_SEED,
            "shots_per_setting": quark_channels.SHOTS,
            "booked_endpoint_label_amplitudes_in_units_of_inverse_sqrt_two": [
                [list(k), v] for k, v in symmetric.items()
            ],
            "field_and_all_cut_records_equal_to_antisymmetric_arm": True,
            "signed_charge_pointer_probabilities_equal_on_all_twelve_settings": True,
            "signed_pointer_plus_by_port": sym_signed.tolist(),
            "measured_charge": round(sym_charge, 9),
            "charge_simultaneous_99_radius": delivered_meter[
                "charge_simultaneous_99_radius"
            ],
            "colour_centre_plus_XY": sym_xy_counts.tolist(),
            "independent_colour_centre_XY": sym_xy.round(9).tolist(),
            "centre_simultaneous_99_radius_including_compilation": delivered_meter[
                "centre_simultaneous_99_radius_including_compilation"
            ],
            "odd_swap_probability_from_delivered_amplitudes": str(sym_odd),
            "colour_pair_antisymmetric_clicks": [sym_odd_count],
            "swap_eigenvalue": int(sym_swap),
            "casimir_from_delivered_amplitudes": str(sym_casimir),
        },
        "neutral_reference_colours": colours,
        "neutral_reference_lower_weak": lower,
        "target_ports": targets,
        "booked_routes": schedules,
        "region_ports": {k: sorted(v) for k, v in regions.items()},
        "before_separation": stages[0],
        "after_first_colour": stages[1],
        "after_antisymmetric_pair": stages[2],
        "after_native_curl": curl,
        "decoupled_final": decoupled[-1],
        "blank": blank,
        "equal_flux_on_both_antisymmetric_branches": True,
        "inverse_exchanges_restore_all_stocks_and_fluxes": True,
        "scope": "Exact controlled replay on the archived port chart. The starting four-stock reference, interior calibration flux, pair preparation and scheduled full exchanges are supplied. The native exchanges generate all outward flux of the destination. The reported turn is reconstructed from signed electric flux, without an independent coherent colour-loop read.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(OUTPUT.read_bytes()):
            raise ValueError("Electric endpoint comparison changed")
        print(
            "Verified the controlled +2/3 pair, compensating endpoint, reciprocal cuts and flux controls."
        )
    else:
        print(json.dumps(result, indent=2))
