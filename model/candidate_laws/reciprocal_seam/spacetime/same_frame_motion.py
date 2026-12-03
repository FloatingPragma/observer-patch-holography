"""Join local stock clicks from a named Level 202 launch without mistaking a centroid for a track."""

import argparse
import json
from math import asin, cos, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ..level202_observer import file_hash
from ..openwave.row_30.cross_level import RUNS, check_digest, require
from .rank_attachment import PORT_SHA


RECEIPT = Path(__file__).with_name("same-frame-motion.json")
FOOTPRINT = 4293383343
A, B_FORWARD, B_REVERSE = 1431127805, 1431127802, 1431127797
STATIONS = (A, B_FORWARD, B_REVERSE)


def clean(value):
    return np.round(value, 12).tolist()


def generator(n, edges):
    incidence = np.zeros((len(edges), n))
    for i, (a, b) in enumerate(edges):
        incidence[i, [a, b]] = [1, -1]
    return csr_matrix(incidence.T @ incidence / 2)


def archive_and_graphs(material, mouths, case, internal, route):
    manifest = json.loads((RUNS / "level202-r3000/level202-central.json").read_bytes())
    n = manifest["buffered_owners"]
    pins = {k: manifest["inputs_sha256"][k] for k in
            ("keys.u64", "rows.u8", "neighbors.u32", "reverse.u8", "core-mask.u8")}
    for k, v in pins.items():
        check_digest(material / k, v)
    check_digest(mouths, PORT_SHA)
    keys = np.memmap(material / "keys.u64", dtype="<u8", shape=(n,), mode="r")
    rows = np.memmap(material / "rows.u8", dtype="u1", shape=(n, 48), mode="r")
    peers = np.memmap(material / "neighbors.u32", dtype="<u4", shape=(n, 3), mode="r")
    backs = np.memmap(material / "reverse.u8", dtype="u1", shape=(n, 3), mode="r")
    core = np.memmap(material / "core-mask.u8", dtype="u1", shape=(n,), mode="r")
    ports = np.memmap(mouths, dtype="u1", shape=(n, 3), mode="r")

    owners = [c["offset"] for c in case["cells"]]
    index = {k: i for i, k in enumerate(owners)}
    ix = keys.searchsorted(owners)
    require(np.all(ix < n) and np.array_equal(keys[ix], owners) and np.all(core[ix] == 1)
            and np.all(rows[ix, 47] == 1), "Patch lacks certified native owners")
    raw_rows, raw_ports = rows[ix], ports[ix]
    require(np.array_equal(raw_ports, [c["mouths"] for c in case["cells"]]), "Native mouths differ")
    expected = set()
    enrolled = set()
    for i, g in enumerate(ix):
        for s in range(3):
            peer_ix = int(peers[g, s])
            if peer_ix >= n or int(keys[peer_ix]) not in index:
                continue
            j = index[int(keys[peer_ix])]
            t = int(backs[g, s])
            require(t < 3 and peers[peer_ix, t] == g and backs[peer_ix, t] == s,
                    "Native gateway lacks reciprocal slot")
            edge = tuple(sorted((12*i + int(raw_ports[i, s]), 12*j + int(raw_ports[j, t]))))
            expected.add(edge)
            if int(raw_rows[i, 7]) & (1 << s) and int(raw_rows[j, 7]) & (1 << t):
                enrolled.add(edge)
    supplied = {tuple(sorted((12*a+p, 12*b+q))) for a, p, b, q in case["gateways"]}
    require(supplied == expected, "Collider gateway survey differs from archive")
    internal_edges = {tuple(sorted((12*i+p, 12*i+q))) for i in range(len(owners))
                      for p, q in internal}
    physical = internal_edges | enrolled

    sites = [(p["station"], p["port"], p["slot"]) for p in route["sites"]]
    head = sites.index((A, 2, 2))
    sites = [sites[(head - 15 + i) % 30] for i in range(30)]
    guide = np.array([12*index[k]+p for k, p, _ in sites])
    require(len(set(guide)) == 30, "Guide contains duplicate material ports")
    ring = {tuple(sorted((a, b))) for a, b in zip(guide, np.roll(guide, -1), strict=True)}
    require(ring <= physical, "Guide includes an unenrolled native link")
    for k, p, s in sites:
        if s is not None:
            require(raw_ports[index[k], s] == p, "Declared guide slot has different native mouth")

    f = case["formation"]
    source, partner, receiver = [f[k] for k in ("source_offset", "partner_offset", "receiver_offset")]
    i, j, k = [index[o] for o in (source, partner, receiver)]
    row, partner_row, receiver_row = raw_rows[[i, j, k]]
    require(row[2] == partner_row[2] == 2 and row[22] == 1 and partner_row[22] == 3,
            "Wrong formed source and untouched partner")
    s, t, u = int(row[3]), int(partner_row[3]), int(row[23])
    v = int(backs[ix[i], u])
    require(peers[ix[i], s] == ix[j] and peers[ix[j], t] == ix[i] and peers[ix[i], u] == ix[k]
            and f["formation_rank"] == int.from_bytes(row[8+2*s:10+2*s], "little"),
            "The birth and appointment do not match their receipts")
    pair = (12*i + int(raw_ports[i,s]), 12*j + int(raw_ports[j,t]))
    require(pair == (12*i+case["source"]["gateway"], 12*j+case["partner"]["gateway"]),
            "Strict birth mouths differ")
    require(receiver_row[37+v] == 16 + 2*int(row[35] & 1) + int(row[36] & 1)
            and int(partner_row[45]) == int(row[34])//4
            and int(partner_row[46]) == int(row[35])//2+2*(int(row[36])//2),
            "The copied and untouched measurements disagree with the source")

    def read(k):
        r = raw_rows[index[k]]
        return {"station": k, "terminal_kind_byte": int(r[22]),
                "terminal_witness_slot": int(r[23]) if r[23] < 3 else None,
                "clock_reading_bits": int(r[33]) if r[33] < 16 else None,
                "booked_outbound_and_return_exposure": [int.from_bytes(r[a:a+2], "little") for a in (40,42)]
                     if r[33] < 16 else None,
                "copy_bytes_by_inbound_gateway_slot": [int(b) if b != 255 else None for b in r[37:40]],
                "untouched_partner_axis_and_bits": [int(b) if b != 255 else None for b in r[45:47]]}

    archive = {"footprint": FOOTPRINT, "raw_inputs_sha256": {**pins, "ports.u8": PORT_SHA},
               "certified_cells": len(owners), "certified_native_gateways": len(expected),
               "reciprocally_enrolled_gateways": len(enrolled),
               "formed_pair_source_partner_and_slots": [source, partner, s, t],
               "third_recipient_slots": [receiver, u, v],
               "original_formed_pair_and_booked_recipient": [read(o) for o in (source, partner, receiver)],
               "candidate_detectors": [read(o) for o in STATIONS],
               "second_clocked_detection_of_this_excitation": None}
    require(all(read(o)["clock_reading_bits"] is None for o in (partner, receiver, *STATIONS)),
            "A potential endpoint hand needs interpretation")
    return archive, sites, guide, pair, sorted(physical), index


def run_branch(h, spectral, stock, scan):
    """A records an occupancy yes/no at t=1. B independently samples its local aperture."""
    n = h.shape[0]
    a, *bs = scan
    energies, modes = spectral

    def evolve(t, v):
        numerical = expm_multiply(-1j*t*h, v)
        phases = np.exp(-1j*t*energies)
        expected = modes @ (np.multiply(phases if v.ndim == 1 else phases[:, None], modes.T @ v))
        np.testing.assert_allclose(numerical, expected, atol=3e-13, rtol=0)
        return numerical

    armed = evolve(1, stock)
    p_a = float(np.sum(abs(armed[a])**2))
    hit = np.zeros(n, dtype=complex)
    hit[a] = armed[a]
    miss = armed - hit

    # Two alternative fine meter bases at A. A complete aperture and the coarse
    # yes/no projector do not depend on which pair of internal heads one rotates.
    fine = np.eye(len(a))
    rotated = fine.copy()
    rotated[:2,:2] = np.array([[1, -1], [1, 1]]) / sqrt(2)
    heads = [fine.T @ armed[a], rotated.T @ armed[a]]
    fine_projection = []
    for basis, coefficients in zip((fine, rotated), heads, strict=True):
        amplitudes = np.zeros((n, len(a)), dtype=complex)
        amplitudes[a] = basis * coefficients
        fine_projection.append(amplitudes)
        require(abs(np.sum(abs(amplitudes)**2)-p_a) < 1e-12, "Meter basis lost complete A weight")

    def distributions(t):
        propagate = evolve(t-1, np.column_stack([hit, miss, *fine_projection]))
        yes, no = propagate[:,:2].T
        untouched = evolve(t, stock)
        np.testing.assert_allclose(untouched, yes+no, atol=1e-12, rtol=0)
        readouts = []
        for b in bs:
            joint = float(np.sum(abs(yes[b])**2))
            missed = float(np.sum(abs(no[b])**2))
            total = joint+missed
            bare = float(np.sum(abs(untouched[b])**2))
            cross = 2 * float(np.vdot(yes[b], no[b]).real)
            require(abs(bare-total-cross) < 1e-12, "Incorrect observer interference law")
            require(0 <= joint <= p_a and 0 <= total <= 1, "Bad observer distribution")
            readouts.append({"joint_A_yes_and_B_yes": joint, "joint_A_no_and_B_yes": missed,
                             "B_yes_conditional_on_A_yes": joint/p_a,
                             "B_yes_with_A_query_outcome_unread": total,
                             "B_yes_without_A_query": bare,
                             "interference_removed_by_A_query": cross,
                             "B_yes_and_A_yes_after_fine_meter_in_two_bases":
                                 clean([np.sum(abs(propagate[b, 2+i*len(a):2+(i+1)*len(a)])**2)
                                        for i in range(2)])})
        return {"detector_exposure": t, "readouts_in_station_order": readouts,
                "held_from_parameter_choices": t == 4}

    return {"A_exposure": 1, "A_yes_probability": p_a,
            "A_fine_head_probabilities_in_two_bases": clean([abs(x)**2 for x in heads]),
            "B": [distributions(t) for t in (2, 4)]}


def run(material, mouths, ldc):
    compact_path, route_path = [ldc / k for k in ("compact-cells.json", "colour-routes.json")]
    compact = json.loads(compact_path.read_bytes())
    case, = [c for c in compact["cases"] if c["id"] == FOOTPRINT and c["board"] == "l202"]
    route, = [r for r in json.loads(route_path.read_bytes())["routes"]
              if r["fixture"] == FOOTPRINT and r["length"] == 30 and r["board"] == "l202"]
    archive, sites, guide, pair, physical, index = archive_and_graphs(material, mouths, case, compact["internal"], route)
    out = {"schema": "reciprocal-seam-v3.same-frame-motion.v1",
           "scope": "Certified Level 202 wiring and original records, then a separately commissioned one-stock exchange launch and local projective detectors with simulated exposure times. No reconstructed volume coordinates, proper time, or inertial frame are assumed.",
           "archive_audit": archive, "detector_A_then_alternative_B_stations": list(STATIONS),
           "ordered_guide_stations_ports_gateway_slots": sites,
           "fixture_inputs_sha256": {p.name: file_hash(p) for p in (compact_path, route_path)}}
    n = 12*len(index)
    h_open = generator(n, physical)
    birth = np.zeros(n)
    birth[list(pair)] = [1/sqrt(2), -1/sqrt(2)]
    values, vectors = eigh(h_open.toarray())
    terminal = expm_multiply(-4j*h_open, birth)
    np.testing.assert_allclose(terminal, vectors @ (np.exp(-4j*values)*(vectors.T @ birth)),
                               atol=3e-13, rtol=0)
    out["birth_herald_probability_with_archived_enrollment"] = float(abs(terminal[guide[15]])**2)
    require(out["birth_herald_probability_with_archived_enrollment"] > .01,
            "Birth herald loses its positive control")

    base = np.zeros(30)
    base[10:20] = sqrt(2/11)*np.sin(pi*np.arange(1, 11)/11)
    directions = (("zero_phase", 0), ("forward_guide_phase", 1), ("reverse_guide_phase", -1))
    h_ring = generator(30, [(i,(i+1)%30) for i in range(30)])
    graph_results = {}
    for name, h, spectral, selection, loc in (
        ("held_guide", h_ring, eigh(h_ring.toarray()), np.arange(30), guide),
        ("side_links_open_as_archived", h_open, (values, vectors), guide, np.arange(n)),
    ):
        scan = [np.flatnonzero(loc//12 == index[o]) for o in STATIONS]
        measures = {}
        for label, sign in directions:
            stock = np.zeros(h.shape[0], dtype=complex)
            stock[selection] = base*np.exp(1j*sign*asin(.5/cos(pi/11))*(np.arange(30)-15))
            require(abs(np.vdot(stock, stock)-1) < 1e-12, "Launch does not contain one tag")
            measures[label] = run_branch(h, spectral, stock, scan)
        graph_results[name] = {"material_ports": h.shape[0], "arms": measures,
                               "detector_ports_by_station": [(loc[s] % 12).tolist() for s in scan]}
    out["joint_detectors_by_graph"] = graph_results
    bare_and_read = []
    rotated_and_plain = []
    comparison = {}
    for setting, result in graph_results.items():
        arms = result["arms"]
        comparison[setting] = {
            label: arms[label]["B"][1]["readouts_in_station_order"][0]["joint_A_yes_and_B_yes"]
            for label, _ in directions
        }
        for label, arm in arms.items():
            for event in arm["B"]:
                for k, receipt in zip(STATIONS[1:], event["readouts_in_station_order"], strict=True):
                    spec = [setting, label, event["detector_exposure"], k]
                    bare_and_read.append([abs(receipt["interference_removed_by_A_query"]), *spec])
                    first, second = receipt["B_yes_and_A_yes_after_fine_meter_in_two_bases"]
                    rotated_and_plain.append([abs(first-second), *spec])
    ring, opened = comparison.values()
    require(ring["forward_guide_phase"] > ring["zero_phase"] > ring["reverse_guide_phase"] and
            opened["forward_guide_phase"] < opened["zero_phase"] < opened["reverse_guide_phase"],
            "The held endpoint no longer discriminates closed and open directional order")
    out["discriminants"] = {
        "held_B_forward_station_joint_probabilities": comparison,
        "maximum_absolute_B_shift_queried_A_vs_sham": max(bare_and_read),
        "maximum_absolute_joint_shift_rotating_fine_A_meter": max(rotated_and_plain),
    }
    return json.loads(json.dumps(out, allow_nan=False, default=int))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path, help="Level 202 authenticated material folder")
    parser.add_argument("mouths", type=Path, help="Archived ports.u8")
    parser.add_argument("ldc", type=Path, help="LDC docs/LSS/data directory")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    d = run(args.material, args.mouths, args.ldc)
    if args.verify:
        expected = json.loads(RECEIPT.read_bytes())

        def compare(a, b):
            if isinstance(a, dict):
                require(a.keys() == b.keys(), "Receipt keys differ")
                for k in a:
                    compare(a[k], b[k])
            elif isinstance(a, list):
                require(len(a) == len(b), "Receipt list lengths differ")
                for x, y in zip(a, b, strict=True):
                    compare(x, y)
            elif isinstance(a, float):
                require(abs(a-b) < 3e-11, "Receipt float differs")
            else:
                require(a == b, "Receipt entry differs")

        compare(d, expected)
        print("Verified the archived endpoints and the two-detector Born records on both graphs.")
    else:
        print(json.dumps(d, indent=2))
