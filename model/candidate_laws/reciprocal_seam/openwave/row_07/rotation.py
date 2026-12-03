"""Measure cyclic transport and signed spatial recharting of the staged weak singles."""

import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from model.executable_model.carrier import cell
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, swap_term
from ..receipts import matches
from ..row_02.compact_lepton_tag import compile_rotation, enact
from ..row_02.defect_comparison.electron_decision.spin_measurement import weak_lift
from ..row_04.local_visibility import aperture
from ..row_04.phase_domain import APERTURE_SHA256, require
from ..row_04.released_phase import field_word
from .exchange_routes import HERALDS, RING, SOURCES, SPUR, STAGING, prepare

HERE = Path(__file__).resolve().parent


def cyclic_word(ring, cut):
    """Shift all six input labels one place forward using the non-cut path."""
    path = [ring[(cut + j) % len(ring)] for j in reversed(range(len(ring)))]
    return tuple(pairwise(path))


def camera_symmetry(chart):
    """Find obstructions to extending a face rotation to the entire enrolled camera."""
    graph = nx.Graph()
    graph.add_nodes_from(chart.sites)
    graph.add_edges_from(chart.edges)
    layers = [Counter(nx.single_source_shortest_path_length(graph, p).values()) for p in RING]
    obstructions = []
    for shift in range(1, len(RING)):
        witness = next(((p, d, counts[d], layers[(i+shift) % len(RING)][d])
                        for i, (p, counts) in enumerate(zip(RING, layers, strict=True))
                        for d in sorted(counts.keys() | layers[(i+shift) % len(RING)].keys())
                        if counts[d] != layers[(i+shift) % len(RING)][d]), None)
        require(witness is not None, "A rotation passed the camera distance-shell test")
        obstructions.append({"cyclic_shift": shift, "site_radius_original_rotated_shell_sizes": witness})
    require(SPUR in chart.neighbors[RING[1]], "Missing enrolled reference spur")
    require(any(set(face) == set(RING) for face in chart.faces), "Rim does not bound an enrolled face")
    return obstructions


def boundary(simplexes, boundary_simplexes):
    result = np.zeros((len(boundary_simplexes), len(simplexes)), dtype=int)
    indices = {simplex: i for i, simplex in enumerate(boundary_simplexes)}
    for j, simplex in enumerate(simplexes):
        for k in range(len(simplex)):
            result[indices[simplex[:k] + simplex[k+1:]], j] = (-1)**k
    return result


def signed_action(simplexes, mapping):
    """Push each canonically oriented simplex forward, including its orientation sign."""
    result = np.zeros((len(simplexes), len(simplexes)), dtype=int)
    indices = {simplex: i for i, simplex in enumerate(simplexes)}
    for j, simplex in enumerate(simplexes):
        turned = tuple(mapping[p] for p in simplex)
        inversions = sum(a > b for i, a in enumerate(turned) for b in turned[i+1:])
        result[indices[tuple(sorted(turned))], j] = (-1)**inversions
    return result


def rim_chart(chart):
    """Transport all six edge meters and the face meter in the isolated rim chart."""
    face, = (f for f in chart.faces if set(f) == set(RING))
    edges = tuple(sorted(tuple(sorted(e)) for e in pairwise(RING + RING[:1])))
    probes = np.eye(7, dtype=int)

    def field_step(values):
        state = ElectricField(edges, dict(zip(edges, map(int, values[:6]), strict=True)), faces=(face,))
        state._magnetic[face] = int(values[6])
        state.step()
        return np.array([state.read(*e) for e in edges] + [state._magnetic[face]], dtype=object)

    instruments = {}
    for name, shift, direction in (("advance_one_site", 1, 1), ("reverse_orientation", 0, -1)):
        mapping = {p: RING[(shift+direction*i) % len(RING)] for i, p in enumerate(RING)}
        image = tuple(mapping[p] for p in face)
        i = face.index(image[0])
        require(image == tuple(face[(i+direction*j) % len(face)] for j in range(len(face))),
                "Transformed face has a different oriented boundary")
        transport = np.zeros((7, 7), dtype=int)
        transport[:6, :6] = signed_action(edges, mapping)
        transport[6, 6] = direction
        for probe in probes:
            require(np.array_equal(transport @ field_step(probe), field_step(transport @ probe)),
                    "Co-rotating the registered rim meters changed its free field law")
        require(np.array_equal(np.linalg.matrix_power(transport, 6), probes),
                "Full rim rechart did not return every meter")
        instruments[name] = {"electric_chart_sign_reversals": int((transport[:6, :6] < 0).sum()),
                             "magnetic_orientation_sign": direction,
                             "independent_exact_free_step_columns": len(probes)}
    return instruments


def cell_actions():
    carrier = cell()
    mesh = nx.Graph()
    mesh.add_edges_from(carrier.seams)
    chains = [tuple((p,) for p in range(carrier.n)), tuple(carrier.seams), tuple(carrier.faces())]
    incidence = [boundary(chains[i+1], chains[i]) for i in range(2)]
    frame, internal_frame = oriented_cell_frames()
    maps = []
    records = []
    for axis in (0, 1):
        turn = sp.diag(*(1 if i == axis else -1 for i in range(3)))
        survey = [tuple(frame[:, p]) for p in range(12)]
        mapping = [survey.index(tuple(turn * frame[:, p])) for p in range(12)]
        word = compile_rotation(mesh, mapping, 0)
        require(enact(12, word, mesh) == mapping, "Stock strokes differ from the spatial half turn")
        actions = [signed_action(level, mapping) for level in chains]
        for i, b in enumerate(incidence):
            require(np.array_equal(actions[i] @ b, b @ actions[i+1]), "Rechart broke signed incidence")
        maps.append(actions)
        records.append({"axis": "xy"[axis], "turned_ports": mapping,
                        "reversed_edges": int((actions[1] < 0).sum()),
                        "reversed_faces": int((actions[2] < 0).sum())})
    for x, y in zip(*maps, strict=True):
        require(np.array_equal(x @ y, y @ x), "The two chart orders differ")

    # Use the same native weak generator words, independently of the address of a sharp lower.
    certificate = json.loads((HERE.parents[1] / "coupled/gauge/atomic-rechart.json").read_bytes())
    native = weak_lift.actual_weak_turns(internal_frame, certificate["two_pulse_vertex_generators"])
    weak = []
    intermediate_charges = []
    lower = np.array([0, 1], complex)
    for record in records:
        row, = (r for r in certificate["port_maps_and_native_word_witnesses"]
                if r["map"] == record["turned_ports"])
        word = row["vertex_generator_words"][0]
        u = weak_lift.lift(native, word)
        require(np.isclose(abs((u @ lower)[0])**2, 1), "Weak half turn did not take lower to upper")
        weak.append(u)
        intermediate_charges.append(CHARGE_THIRDS[WEAK_UP])
    x, y = weak
    require(np.allclose(x @ y, -y @ x, atol=1e-12), "Native weak orders do not anticommute")
    for order in (x @ y, y @ x):
        require(np.isclose(abs((order @ lower)[1])**2, 1), "Final weak charge changed")
    return {"cell_chain_dimensions": list(map(len, chains)), "proper_spatial_half_turns": records,
            "geometric_XY_versus_YX_on_every_signed_column": 1,
            "weak_XY_versus_YX_on_lower": -1, "weak_charge_after_first_half_turn_thirds": intermediate_charges,
            "initial_and_final_weak_charge_thirds": CHARGE_THIRDS[WEAK_DOWN],
            "fixed_lower_internal_sector_dimension": CHARGE_THIRDS[1:6].count(CHARGE_THIRDS[WEAK_DOWN])}


def circuit(chart, stocks, field, cuts, ticks):
    """Apply the registered full-stock operation with its electric current at each stroke."""
    stocks = stocks.copy()
    field = deepcopy(field)
    origins = {p: p for p in RING}
    for step, cut in enumerate(cuts, start=1):
        for p, q in cyclic_word(RING, cut):
            require(q in chart.neighbors[p], "Rotation stroke traversed an unenrolled seam")
            term = swap_term(stocks[p], stocks[q], field.read(p, q))
            require(term.amplitude == 1 and term.collar is None, "Swap changed the controller phase")
            field.apply_term(p, q, term)
            stocks[p], stocks[q] = term.left, term.right
            origins[p], origins[q] = origins[q], origins[p]
            if ticks:
                field.step()
        require(all(origins[RING[(i+step) % len(RING)]] == p for i, p in enumerate(RING)),
                "The registered word permutes the wrong material inputs")
    divergence = field.divergence()
    require(all(divergence.get(p, 0) == CHARGE_THIRDS[s] for p, s in stocks.items()), "Gauss mismatch")
    return stocks, field


def path_ports(overlap, phase=1):
    """Neutral two-arm control with a real, independently set reference phase."""
    require(phase in (-1, 1) and overlap in (0, 1), "Unsupported sharp path comparison")
    return {"bright": str(Fraction(1 + phase*overlap, 2)), "dark": str(Fraction(1 - phase*overlap, 2))}


def readings(chart, active, reference):
    electric, magnetic = (tuple(x-y for x, y in zip(a, b, strict=True)) for a, b in zip(
        field_word(chart, active), field_word(chart, reference), strict=True))
    around = [active.read(a, b)-reference.read(a, b) for a, b in pairwise(RING + RING[:1])]
    face, = (i for i, f in enumerate(chart.faces) if set(f) == set(RING))
    overlap = int(not any(electric) and not any(magnetic))
    return {"changed_signed_seams": sum(bool(x) for x in electric),
            "changed_oriented_faces": sum(bool(x) for x in magnetic),
            "electric_along_rim_thirds": list(map(str, around)),
            "oriented_face": chart.faces[face], "magnetic_on_oriented_face": str(magnetic[face]),
            "sharp_field_overlap": overlap, "neutral_path_ports": path_ports(overlap)}


def run():
    chart = aperture()
    survey = camera_symmetry(chart)
    banks = []
    schedules = {"fixed_cut": (0,)*6, "rotating_cut": tuple(range(6))}
    for herald in HERALDS:
        stocks, field = prepare(chart, herald)
        for ticks in (0, 1):
            idle = deepcopy(field)
            for _ in range(30*ticks):
                idle.step()
            for name, cuts in schedules.items():
                final, active = circuit(chart, stocks, field, cuts, ticks)
                require(final == stocks, "Full material turn failed to close")
                panel = readings(chart, active, idle)
                banks.append({"moving_heralds": herald, "ticks_per_stroke": ticks, "compiler": name,
                              "measurements_relative_to_equal_time_idle": panel})
    return {"enrolled_aperture_sha256": APERTURE_SHA256,
            "source_contacts": SOURCES, "commanded_staging_moves": STAGING, "ring": RING,
            "scope": {
                "rim": "One block acts as a cyclic permutation on six owners of the enrolled face. "
                       "The construction assigns no measured angle or spin frame to this motion.",
                "command": "A neutral path controller commands full native swaps and a common electric clock "
                           "on matched replicas of each herald. No historical owner performed this circuit.",
                "cell": "The separate twelve-port angles come from the surveyed material frame of a carrier cell. "
                        "The signed edge and face permutations are passive changes of reading coordinates.",
                "weak": "The weak pulse comparator acts in the conjugate internal frame of the same cell type. "
                        "The first half turn takes the local lower into the neutral upper sector.",
                "physical_scope": "A calibrated rotation of an isolated charged excitation with its spatial "
                                  "frame and dressing would require an additional physical operation."},
            "original_addresses_move_one_port_per_block": True,
            "omitted_cut_schedules": schedules,
            "isolated_face_chart": rim_chart(chart),
            "full_camera_distance_shell_obstructions": survey, "local_cell_rechart": cell_actions(),
            "probability_of_each_moving_herald": "1/4",
            "clock_and_current_on_issued_conditional_preparations": banks,
            "controller_calibration_on_identical_arms": {"idle": path_ports(1), "neutral_path_Z": path_ports(1, -1)}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true", help="compare all records with the stored receipt")
    args = parser.parse_args()
    result = run()
    path = HERE / "rotation.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    elif not matches(path, result):
        raise ValueError("Rotation records differ from the receipt")
    print("Verified spatial chart actions and clock-matched electric rotation circuits.")
