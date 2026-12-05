"""Family label premise: one pi contact against the registered whole-stock route on a source and a receiver.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/family_label/transport_test.py

The register of this test is the twelve-port address of one load-one stock of charge -e (lower weak level), held
coherently over the ports of its owner. It is a commissioned construction. Under the registered law a settled
single holds a sharp mouth pointer at the terminal cut (coupled/row_schema.json, launched_address) and no port
frame enters primary settlement. The coherent register is supplied as in the matched spatial-clock cohort and the
joined-cell channel of model/experiments/joined_seam.

The label under test is the rank-three band of the cell (adjacency level sqrt 5, seam cost 5 - sqrt 5). Its three
values are the frame coordinates x, y, z of the registered oriented cell frame: a basis declared by this test.

Operations, all taken from registered code:
  * closed-cell exchange 2H = 85 - A (joined_seam.replay.one_cell_spatial_channel);
  * collar exchange 2H = 17 D - A with open gateway seams (particles/FLAVOUR_TRANSPORT.md);
  * one pi contact on a gateway seam;
  * the 84-contact whole-stock route of joined_seam.current_epoch.gateway_clock_transfer, defined on two copies of
    the cell joined at port 0 of each;
  * the twelve port generators H_p = P_p - Q_p on the five-level code (coupled.joint_structure.turns).
Readers at the receiver: the home load and the sharp port address.

Receiver laws are exact in Q(sqrt 5). Counts of commuting operators are exact integer ranks, repeated as counts of
vanishing singular values in floating point. They are diagnostics of the computation. Writes transport-test.json
beside this file.
"""
import gzip
import json
import os
import re
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
import sympy as sp
from sympy import QQ, ZZ
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam import electric  # noqa: E402
from model.candidate_laws.reciprocal_seam.coupled import joint_structure  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS, isomorphism  # noqa: E402
from model.experiments.joined_seam import current_epoch  # noqa: E402
from model.experiments.joined_seam.replay import LOADS, one_cell_spatial_channel  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
SEED = {"level202": 2026120202}
# The run manifest observations/level202-r7904/manifest.json lives with the release archive, outside the
# repository. Its digest is recorded here as a constant. The script reads the registered tile.
LEVEL202_MANIFEST_SHA256 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
LAW = "model/candidate_laws/reciprocal_seam"
TILE = f"{LAW}/openwave/row_12/submission_preparation/source/compact-cells.json.gz"
LEAN = "Lean/Screen/A5FamilyBand.lean"
MODULES = ("model/executable_model/carrier.py", "model/experiments/joined_seam/current_epoch.py",
           "model/experiments/joined_seam/replay.py", f"{LAW}/electric.py", f"{LAW}/coupled/joint_structure.py")
COMPONENT, SOURCE, RECEIVER = 4293383343, 1431127786, 1431127787
VALUES = "xyz"
R5 = sp.sqrt(5)
K5 = QQ.algebraic_field(R5)


def digest(relative):
    return sha256((RER / relative).read_bytes()).hexdigest()


def canon(expression):
    """The canonical form a + b sqrt 5 of an element of Q(sqrt 5)."""
    value = sp.expand(sp.radsimp(sp.expand(expression)))
    rational = value.subs(R5, 0)
    surd = sp.expand((value - rational) / R5)
    if not (rational.is_rational and surd.is_rational):
        raise ValueError(f"{expression} is outside Q(sqrt 5)")
    return rational + surd * R5


def number(expression):
    """An element of Q(sqrt 5) as its exact form and its decimal value."""
    value = canon(expression)
    return [str(value), round(float(value), 6)]


def rank_q5(matrix):
    rows = [[K5.from_sympy(canon(entry)) for entry in row] for row in matrix.tolist()]
    return DomainMatrix(rows, matrix.shape, K5).rank()


def transposition(size, a, b):
    out = np.eye(size, dtype=np.int64)
    out[[a, b]] = out[[b, a]]
    return out


def cell_adjacency(cells=1, extra=0, gates=()):
    size = 12 * cells + extra
    out = np.zeros((size, size), dtype=np.int64)
    for cell in range(cells):
        for a, b in CELL_SEAMS:
            out[12 * cell + a, 12 * cell + b] = out[12 * cell + b, 12 * cell + a] = 1
    for a, b in gates:
        out[a, b] = out[b, a] = 1
    return out


def exchange(adjacency):
    """Twice the one-stock generator 8 D + (D - A)/2 of the declared exchange and squared-load contrast."""
    return 17 * np.diag(adjacency.sum(axis=1)) - adjacency


def commutation_system(operations):
    size = operations[0].shape[0]
    unit = np.eye(size, dtype=np.int64)
    rows = np.vstack([np.kron(g, unit) - np.kron(unit, g.T) for g in operations])
    return rows[np.any(rows != 0, axis=1)]


def commuting_operators(operations):
    """Dimension of the space of matrices that commute with every operation: exact rank, then singular values."""
    system = commutation_system(operations)
    unknowns = system.shape[1]
    exact_rank = DomainMatrix([[ZZ(int(v)) for v in row] for row in system.tolist()], system.shape, ZZ).to_sparse().rank()
    singular = np.linalg.svd(system.astype(float), compute_uv=False)
    kept = singular[singular > 1e-8]
    return {"dimension_by_exact_integer_rank": unknowns - exact_rank,
            "dimension_by_singular_values": int(unknowns - len(kept)),
            "smallest_nonzero_singular_value": round(float(kept.min()), 6)}


def commutes(left, right):
    return (left * right - right * left).applyfunc(sp.expand).is_zero_matrix


def fixture():
    tile = json.loads(gzip.decompress((RER / TILE).read_bytes()))
    if [tuple(seam) for seam in tile["internal"]] != list(CELL_SEAMS):
        raise SystemExit("The tile and the carrier list different cell seams")
    case = next(c for c in tile["cases"] if c["board"] == "l202" and c["formation"]["component_id"] == COMPONENT)
    offsets = [cell["offset"] for cell in case["cells"]]
    s, r = offsets.index(SOURCE), offsets.index(RECEIVER)
    booked = next((a, b) if i == s else (b, a) for i, a, j, b in case["gateways"] if {i, j} == {s, r})
    regular = sum(sorted(cell["mouths"]) in ([0, 2, 8], [1, 3, 10]) for cell in case["cells"])
    return case, booked, case["cells"][s]["mouths"], regular


def frame_values():
    frame, conjugate = current_epoch.oriented_cell_frames()
    norm = sp.expand(frame[0, :].dot(frame[0, :]))
    adjacency = sp.Matrix(cell_adjacency().tolist())
    for k in range(3):
        if not (adjacency * frame[k, :].T - R5 * frame[k, :].T).applyfunc(sp.expand).is_zero_matrix:
            raise SystemExit("A frame coordinate lies outside the band")
    if (frame * frame.T).applyfunc(sp.expand) != norm * sp.eye(3):
        raise SystemExit("The frame coordinates are not orthogonal with a common norm")
    return frame, conjugate, norm


def receiver_record(amplitudes, norm):
    """Home-load and port-address laws at the receiver from the exact amplitudes on its twelve ports."""
    weights = [canon(a**2 / norm) for a in amplitudes]
    arrival = canon(sum(weights))
    law = None if arrival == 0 else [canon(w / arrival) for w in weights]
    return arrival, law


def total_variation(first, second):
    return canon(sum(sp.Abs(canon(a - b)) for a, b in zip(first, second, strict=True)) / 2)


def transport(frame, norm, operator):
    """Apply an address operator on S + R (sites 0..11 and 12..23) to the three band values prepared at S."""
    arrivals, laws, columns = {}, {}, []
    for k, name in enumerate(VALUES):
        prepared = sp.Matrix(list(frame[k, :]) + [0] * 12)
        received = (operator * prepared)[12:, :]
        arrivals[name], laws[name] = receiver_record(list(received), norm)
        columns.append(received)
    pairs = ("xy", "xz", "yz")
    home = {a + b: canon(sp.Abs(canon(arrivals[a] - arrivals[b]))) for a, b in pairs}
    port = {a + b: total_variation(laws[a], laws[b]) for a, b in pairs
            if laws[a] is not None and laws[b] is not None}
    return {"home_load_reader_probability_of_load_one_at_R": {name: number(v) for name, v in arrivals.items()},
            "home_load_reader_total_variation_between_values": {pair: number(v) for pair, v in home.items()},
            "sum_of_the_three_arrival_probabilities": number(sum(arrivals.values())),
            "rank_of_the_map_from_the_band_of_S_to_the_ports_of_R": rank_q5(sp.Matrix.hstack(*columns)),
            "port_reader_law_at_R_given_arrival": {name: None if law is None else [str(v) for v in law]
                                                   for name, law in laws.items()},
            "port_reader_total_variation_between_arriving_values": {pair: number(v) for pair, v in port.items()}}


def one_contact(frame, norm, source_port, receiver_port, construction):
    operator = sp.Matrix(transposition(24, source_port, 12 + receiver_port).tolist())
    out = {"construction": construction, "gateway_seam_S_port_R_port": [source_port, receiver_port]}
    out.update(transport(frame, norm, operator))
    return out


def route_word():
    record = current_epoch.gateway_clock_transfer()
    contacts = [tuple(c) for c in record["isolated_seam_dwell_order"]]
    seams = {frozenset((12 * cell + a, 12 * cell + b)) for cell in range(2) for a, b in CELL_SEAMS}
    seams.add(frozenset(record["gateway"]))
    word = np.eye(24, dtype=np.int64)
    for a, b in contacts:
        word = transposition(24, a, b) @ word
    swap = np.block([[np.zeros((12, 12), dtype=np.int64), np.eye(12, dtype=np.int64)],
                     [np.eye(12, dtype=np.int64), np.zeros((12, 12), dtype=np.int64)]])
    facts = {"gateway_seam": record["gateway"], "contacts": len(contacts), "first_contact": list(contacts[0]),
             "contacts_on_the_gateway_seam": sum(frozenset(c) == frozenset(record["gateway"]) for c in contacts),
             "every_contact_is_a_seam_of_the_joined_pair": all(frozenset(c) in seams for c in contacts),
             "word_is_the_exchange_of_corresponding_addresses": bool(np.array_equal(word, swap))}
    return word, facts


def operation_sets(frame, word):
    closed = exchange(cell_adjacency(2))                 # one generator on the pair: equal exposure of both cells
    only_s, only_r = closed.copy(), closed.copy()
    only_s[12:, 12:] = 0
    only_r[:12, :12] = 0
    open_seam = exchange(cell_adjacency(2, gates=[(0, 12)]))
    contact = transposition(24, 0, 12)
    sets = (("closed_cell_exchange_of_each_cell_and_route", [closed, word]),
            ("closed_cell_exchange_of_S_and_of_R_at_separate_exposures_and_route", [only_s, only_r, word]),
            ("closed_cell_exchange_of_each_cell_route_and_one_contact_on_the_gateway_seam", [closed, word, contact]),
            ("collar_exchange_with_the_gateway_seam_open_and_route", [open_seam, word]))
    out = {"one_closed_cell": commuting_operators([exchange(cell_adjacency())])}
    for name, operations in sets:
        entry = commuting_operators(operations)
        exact_ops = [sp.Matrix(g.tolist()) for g in operations]
        values = {}
        band = sp.zeros(24)
        for k, label in enumerate(VALUES):
            projector = frame[k, :].T * frame[k, :]            # norm times the projector onto value k
            both = sp.diag(projector, projector)
            values[label] = all(commutes(both, g) for g in exact_ops)
            band += both
        entry["value_projectors_on_S_and_R_commute_with_every_operation"] = values
        entry["band_projector_commutes_with_every_operation"] = all(commutes(band, g) for g in exact_ops)
        out[name] = entry
    return out


def held_receivers(mouths):
    """S with its three mouths open onto three held receiver sites, under single contacts."""
    gates = [(mouth, 12 + k) for k, mouth in enumerate(mouths)]
    generator = exchange(cell_adjacency(1, extra=3, gates=gates))
    contacts = [transposition(15, a, b) for a, b in gates]
    with_contacts = commuting_operators([generator] + contacts)
    adjacency = cell_adjacency()
    conditions = np.vstack([adjacency + np.eye(12, dtype=np.int64)] + [np.eye(12, dtype=np.int64)[[m]] for m in mouths])
    trapped = sp.Matrix(conditions.tolist()).nullspace()
    fixed = True
    for mode in trapped:
        full = sp.Matrix(list(mode) + [0, 0, 0])
        fixed &= (sp.Matrix(generator.tolist()) * full - 86 * full).is_zero_matrix
        fixed &= all((sp.Matrix(c.tolist()) * full - full).is_zero_matrix for c in contacts)
    reached = [sp.Matrix([int(i == 12) for i in range(15)])]
    grew = True
    while grew:
        grew = False
        for operation in [generator] + contacts:
            for vector in list(reached):
                image = sp.Matrix(operation.tolist()) * vector
                if sp.Matrix.hstack(*reached, image).rank() > len(reached):
                    reached.append(image)
                    grew = True
    return {"mouths_of_S": list(mouths), "sites": 15,
            "collar_exchange_and_three_single_contacts": with_contacts,
            "collar_exchange_alone": commuting_operators([generator]),
            "block_reached_from_a_receiver_site": len(reached),
            "trapped_modes_of_the_five_band_with_zero_amplitude_at_the_mouths": len(trapped),
            "trapped_modes_have_level_86_and_are_fixed_by_every_contact": bool(fixed),
            "commuting_operators_equal_one_plus_operators_on_the_trapped_modes":
                with_contacts["dimension_by_exact_integer_rank"] == 1 + len(trapped) ** 2 and len(reached) + len(trapped) == 15}


def closed_cell_levels():
    registered = one_cell_spatial_channel()
    if registered["all_open_free_generator_on_carried_code"] != "(L/2 + 40 I) tensor I_5":
        raise SystemExit("The registered closed-cell generator changed")
    x = sp.Symbol("x")
    generator = sp.Matrix(exchange(cell_adjacency()).tolist())
    factors = sp.factor_list(generator.charpoly(x).as_expr(), extension=R5)[1]
    levels = sorted(((sp.solve(f, x)[0], int(m)) for f, m in factors), key=lambda item: float(item[0]))
    return {"registered_generator": registered["all_open_free_generator_on_carried_code"],
            "levels_of_2H_with_multiplicity": [[str(level), m] for level, m in levels],
            "band_level_of_2H": str(85 - R5),
            "band_level_multiplicity": next(m for level, m in levels if sp.expand(level - 85 + R5) == 0),
            "registered_band_rank": registered["slow_spatial_rank"],
            "registered_band_seam_cost": registered["slow_laplacian_eigenvalue"]}


def nullity(matrices, size, field):
    rows = []
    for g in matrices:
        entries = g.to_list()
        for i in range(size):
            for j in range(size):
                row = [field.zero] * (size * size)
                for m in range(size):
                    row[m * size + j] += entries[i][m]
                    row[i * size + m] -= entries[m][j]
                rows.append(row)
    return size * size - DomainMatrix(rows, (len(rows), size * size), field).rank()


def code_register(frame, conjugate):
    field = joint_structure.FIELD
    projectors, _ = joint_structure.turns()
    generators = [joint_structure.direct_sum(p, -q) for p, q in projectors]
    weak = [DomainMatrix([row[3:] for row in g.to_list()[3:]], (2, 2), field) for g in generators]
    colour = [DomainMatrix([row[:3] for row in g.to_list()[:3]], (3, 3), field) for g in generators]
    epoch = [current_epoch.exact(g) for g in current_epoch.port_generators(frame, conjugate)]
    return {"twelve_generators_P_minus_Q_exact": nullity(generators, 5, field),
            "colour_block_alone": nullity(colour, 3, field), "weak_block_alone": nullity(weak, 2, field),
            "twelve_generators_of_the_current_epoch_rule_exact": nullity(epoch, 5, current_epoch.FIELD),
            "reading": "dimension 2 is the span of the colour and weak block identities"}


def charge_minus_e_readers():
    lower, double, vacant = 5, electric.DOUBLE, electric.VACANT
    priors = (0, 3, Fraction(-7, 3), 11)
    shifts = {name: [str(electric.swap_term(stock, vacant, f).flux - f) for f in priors]
              for name, stock in (("lower_weak_single", lower), ("double", double))}
    strict = {}
    for term in electric.repair_terms(double, vacant, 0):
        key = (term.left, term.right, int(term.flux))
        strict[key] = strict.get(key, 0) + sp.nsimplify(sp.Abs(sp.sympify(term.amplitude)) ** 2)
    return {"charge_in_thirds_of_e": {"lower_weak_single": electric.CHARGE_THIRDS[lower], "double": electric.CHARGE_THIRDS[double]},
            "home_load": {"lower_weak_single": LOADS[lower], "double": LOADS[double]},
            "seam_flux_shift_of_a_booked_exchange_with_a_vacancy_in_thirds_of_e": shifts,
            "prior_fluxes": [str(f) for f in priors],
            "strict_write_of_double_and_vacancy": [
                {"left_label": left, "right_label": right, "flux_in_thirds_of_e": flux, "probability": str(p)}
                for (left, right, flux), p in sorted(strict.items())],
            "quiet_service_of_lower_single_and_vacancy_terms": len(electric.repair_terms(lower, vacant, 0))}


def lean_table(source, name):
    body = re.search(rf"def {name} : List \(List Int\) := \[(.*?)\]\]", source, re.S).group(1) + "]"
    return [[int(v) for v in row.split(",")] for row in re.findall(r"\[([-\d,\s]+)\]", body)]


def selected_band(frame, norm):
    """The band of this test against the projector table of the Lean selection theorem."""
    source = (RER / LEAN).read_text()
    adjacency, real, surd = (lean_table(source, name) for name in ("At", "Xt", "Yt"))
    edges = [(i, j) for i in range(12) for j in range(i + 1, 12) if adjacency[i][j]]
    relabel = isomorphism(CELL_SEAMS, edges)
    equal = relabel is not None
    for a in range(12):
        for b in range(12):
            ours = 40 * sum(frame[k, a] * frame[k, b] for k in range(3))
            theirs = (real[relabel[a]][relabel[b]] + R5 * surd[relabel[a]][relabel[b]]) * norm
            equal &= sp.expand(ours - theirs) == 0
    candidate = re.search(r'\("3", 3, \((-?\d+), (-?\d+)\), 1\)', source)
    cost = int(candidate.group(1)) + int(candidate.group(2)) * R5
    return {"lean_theorem": "OPH.A5FamilyBand.family_band_selected",
            "lean_selected_candidate": {"label": "3", "rank": 3, "seam_cost": str(cost)},
            "band_of_this_test": {"rank": 3, "adjacency_level": str(R5), "seam_cost": str(5 - R5)},
            "port_relabelling_from_the_cell_seams_to_the_lean_table": relabel,
            "lean_projector_table_equals_the_band_projector_of_the_cell": bool(equal)}


def compact(value, depth=0):
    """JSON with one key per line; a list without objects stays on one line, a long list of rows gets one row per line."""
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(key)}: {compact(item, depth + 1)}" for key, item in value.items())
        return "{\n" + body + "\n" + close + "}"
    if isinstance(value, list) and any(isinstance(item, dict) for item in value):
        return "[\n" + ",\n".join(pad + compact(item, depth + 1) for item in value) + "\n" + close + "]"
    if isinstance(value, list) and value and all(isinstance(item, list) for item in value) and len(json.dumps(value)) > 100:
        return "[\n" + ",\n".join(pad + json.dumps(item) for item in value) + "\n" + close + "]"
    return json.dumps(value)


def main():
    case, booked, mouths, regular = fixture()
    frame, conjugate, norm = frame_values()
    gram = sp.Matrix(3, 3, lambda i, j: canon(sum(frame[k, mouths[i]] * frame[k, mouths[j]] for k in range(3)) / norm))
    word, route_facts = route_word()
    epoch_pair = ("two copies of the cell joined at port 0 of each, the gateway control of the registered current"
                  " epoch; S is the source cell and R the receiver cell")
    route = {"construction": epoch_pair}
    route.update(route_facts)
    route.update(transport(frame, norm, sp.Matrix(word.tolist())))
    result = {
        "release": RELEASE, "seed": SEED,
        "inputs": {"release_run_manifest_level202_r7904_sha256": LEVEL202_MANIFEST_SHA256,
                   "level202_tile_sha256": digest(TILE),
                   "level202_tile_decompressed_sha256": sha256(gzip.decompress((RER / TILE).read_bytes())).hexdigest(),
                   "fixture_archive_sha256": case["archive_sha256"],
                   "lean_family_band_sha256": digest(LEAN),
                   "registered_modules_sha256": {name: digest(name) for name in MODULES}},
        "register": "twelve-port address of one load-one stock of charge -e: a commissioned construction; a settled"
                    " single holds a sharp mouth pointer at the terminal cut and primary settlement has no port frame",
        "band_values": {"basis": "frame coordinates x, y, z of the registered oriented cell frame, declared by this test",
                        "squared_norm_of_each_coordinate": str(norm),
                        "weight_at_the_mouths_of_S": {str(m): [str(canon(frame[k, m] ** 2 / norm)) for k in range(3)]
                                                      for m in mouths},
                        "band_gram_matrix_of_the_mouths_of_S": [[str(v) for v in gram.row(i)] for i in range(3)],
                        "rank_of_that_gram_matrix": rank_q5(gram)},
        "fixture": {"component": COMPONENT, "S": SOURCE, "R": RECEIVER, "booked_gateway_S_port_R_port": list(booked),
                    "mouths_of_S": mouths, "cells": len(case["cells"]), "cells_with_a_regular_mouth_triple": regular},
        "one_contact_on_the_fixture_gateway": one_contact(
            frame, norm, *booked, f"S = owner {SOURCE} and R = owner {RECEIVER} of the Level 202 fixture"),
        "one_contact_first_of_the_route": one_contact(frame, norm, 0, 0, epoch_pair),
        "whole_stock_route": route,
        "commuting_operators": operation_sets(frame, word),
        "S_with_three_held_receivers": held_receivers(mouths),
        "closed_cell_levels": closed_cell_levels(),
        "code_register_commuting_operators": code_register(frame, conjugate),
        "readers_on_charge_minus_e": charge_minus_e_readers(),
        "selected_band": selected_band(frame, norm),
    }
    text = compact(result) + "\n"
    (HERE / "transport-test.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
