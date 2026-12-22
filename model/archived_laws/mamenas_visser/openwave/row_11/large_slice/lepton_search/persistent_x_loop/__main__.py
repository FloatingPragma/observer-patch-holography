"""Measure the persistent electric readout left by a tagged closed X path."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..dressed_flux.__main__ import geometry
from ..electron_spin_charge import charge_readout
from ..shared_gauge_link.__main__ import dressed_exchange
from ..spectator_work_meter import enrolled, lab

OUT = Path(__file__).with_name("receipt.json")
PORTS = (8, 9, 1)
EDGES = ((8, 9), (1, 9), (1, 8))
DATES = (1, 2, 1000)
SHAPE = (6, 6, 6, 3, 3, 3)
TOL = 2e-12


def archive_panels():
    owners, words, _, digest = enrolled()
    original = json.loads(lab.RECEIPT.read_bytes())["capture"]
    sectors = (words[:, None] >> np.arange(12)) & 1
    menu = np.array([[lab.sim.rotation(*pair, count).real for count in range(9)]
                     for pair in (*lab.law.LABELLING, lab.PORTS)])
    frames = np.broadcast_to(np.eye(3), (2, 12, 3, 3)).copy()
    pairs = (*lab.law.LABELLING, lab.PORTS)
    edge_ids = [lab.law.LABELLING.index(edge) for edge in EDGES]
    panels = []
    observer_digest = sha256()
    verified = [0, 0]
    for sweep in range(DATES[-1]):
        order = list(range(30) if sweep % 2 == 0 else reversed(range(30)))
        start = min(map(order.index, edge_ids))
        banks = np.zeros((2, 31), dtype=np.uint8)
        selected = sweep + 1 in DATES
        for position, service in enumerate((*order, 30)):
            p, q = pairs[service]
            if selected and position == start:
                incoming = frames[0, list(PORTS)].copy()
            if service < 30:
                overlap = np.einsum("ai,ai->a", frames[:, p, :, 0], frames[:, q, :, 0])
                minus = (1 - (sectors[:, p] == sectors[:, q]) * overlap**2) / 2
                signs = lab.DRAW(sweep, lab.sim.INTERNAL, service, owners, 8) < minus[:, None]
                banks[:, service] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
                counts = signs.sum(axis=1)
                for owner, port in product(range(2), (p, q)):
                    k = 3 * sectors[owner, port]
                    frames[owner, port] = menu[service, counts[owner], k:k+3, k:k+3] @ frames[owner, port]
            else:
                overlap = np.dot(frames[0, p, :, 0], frames[1, q, :, 0])
                signs = lab.DRAW(sweep, lab.sim.EXTERNAL, 1, (owners[0],), 8)[0] < (1-overlap**2)/2
                banks[:, 30] = np.packbits(signs, bitorder="little")[0]
                for owner, port in enumerate((p, q)):
                    k = 3 * sectors[owner, port]
                    frames[owner, port] = menu[service, signs.sum(), k:k+3, k:k+3] @ frames[owner, port]
        day = sweep + 1
        if f"sign{day}" in original:
            saved = np.frombuffer(bytes.fromhex(original[f"sign{day}"]), "u1").reshape(2, 33)
            np.testing.assert_array_equal(banks, saved[:, [*range(30), 31]])
            verified[0] += banks.size * 8
        draws = lab.DRAW(sweep, lab.sim.READER, 0, owners, 24).reshape(2, 2, 12)
        clicks = ((draws < (1-frames[:, None, :, 0, 0]**2)) @ (1 << np.arange(12))).astype("<u2")
        if f"click{day}" in original:
            expected = np.frombuffer(bytes.fromhex(original[f"click{day}"]), "<u2").reshape(2, 2)
            np.testing.assert_array_equal(clicks, expected)
            verified[1] += 48
        observer_digest.update(banks.tobytes() + clicks.tobytes())
        if selected:
            # Include all held service through the ordinary gateway, then
            # read the shared links at the sweep's terminal appointment.
            visits = [(s, int(banks[0, s])) for s in (*order[start:], 30)]
            direction = 1 if visits[0][0] == edge_ids[0] else -1
            panels.append((day, direction, incoming, visits))
    return panels, {"capture_sha256": digest, "ordinary_history_sha256": observer_digest.hexdigest(),
                    "replayed_sweeps": DATES[-1], "archive_sign_and_terminal_bits_verified": verified}


def graph_meters():
    labels = lean_labels(cell())
    boundary, _, _ = geometry(labels)
    links = np.zeros((3, 30), dtype=int)
    for i, (pair, arrow) in enumerate(zip(EDGES, (1, -1, 1), strict=True)):
        links[i, lab.law.LABELLING.index(pair)] = arrow
    np.testing.assert_array_equal(
        boundary @ links.T,
        np.column_stack([np.eye(12, dtype=int)[b] - np.eye(12, dtype=int)[a]
                         for a, b in zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True)]))
    np.testing.assert_array_equal(boundary @ links.sum(axis=0), 0)
    fields = np.asarray(list(product((-1, 0, 1), repeat=3))) @ links
    sectors = np.indices((6, 6, 6)).reshape(3, -1).T // 3
    endpoint = np.eye(12)[list(PORTS)]
    rhs = sectors @ endpoint
    divergence = fields @ boundary.T
    return links, rhs, divergence


def visit_permutations():
    # Reuse the bounded involution already checked on the independently
    # calibrated X link, now with a separate persistent register per seam.
    shape = list(SHAPE)
    indices = np.arange(np.prod(shape)).reshape(shape)
    perm = dressed_exchange()
    out = {}
    for i, pair in enumerate(EDGES):
        axes = (i, (i+1) % 3, i+3)
        reordered = np.moveaxis(indices, axes, (0, 1, 2))
        lifted = reordered.reshape(108, -1)[perm].reshape(reordered.shape)
        out[pair] = np.moveaxis(lifted, (0, 1, 2), axes).ravel()
        np.testing.assert_array_equal(out[pair][out[pair]], np.arange(indices.size))
    return out


def turn_axes(wave, pair, turn):
    for port in pair:
        if port in PORTS:
            axis = PORTS.index(port)
            wave = np.moveaxis(np.tensordot(turn, wave, axes=(1, axis)), 0, axis)
    return wave


def initialize(incoming, stock):
    wave = np.zeros(SHAPE, dtype=complex)
    launch = [incoming[0, :, int(stock == "y")], incoming[1, :, 0], incoming[2, :, 0]]
    if stock != "blank":
        wave[3:, :3, :3, 1, 1, 1] = np.einsum("i,j,k->ijk", *launch)
    else:
        wave[:3, :3, :3, 1, 1, 1] = np.einsum("i,j,k->ijk", *launch)
    return wave


def branch_instrument(incoming, visits, direction, arm, stock, permutations, rhs, divergence):
    branches = [(initialize(incoming, stock), 8, incoming[0, :, 0], ())]
    source_load = 0 if stock == "blank" else np.eye(12)[8]
    # Gauss compares these independently read positions with signed levels.
    valid = np.all((rhs-source_load)[:, None, :] == divergence[None, :, :], axis=-1)
    mismatch = []
    for j, byte in visits:
        pair = (*lab.law.LABELLING, lab.PORTS)[j]
        turn = lab.sim.rotation(*pair, byte.bit_count())
        retained = pair in EDGES and arm != "ordinary"
        if arm == "stopped" and pair == (EDGES[-1] if direction > 0 else EDGES[0]):
            retained = False
        next_branches = []
        for wave, mark, x, tape in branches:
            if not retained:
                next_branches.append((turn_axes(wave, pair, turn), mark,
                                      turn[3:, 3:] @ x if mark in pair else x, tape))
                continue
            swapped = (wave.swapaxes(*(PORTS.index(p) for p in pair)) if arm == "bare"
                       else wave.ravel()[permutations[pair]].reshape(SHAPE))
            target = next(p for p in pair if p != mark) if mark in pair else mark
            for sign in (1, -1):
                branch = (wave + sign*swapped) / 2
                analyzer = x
                if sign == -1:
                    branch = turn_axes(branch, pair, turn)
                    if target in pair:
                        analyzer = turn[3:, 3:] @ x
                next_branches.append((branch, target, analyzer, (*tape, sign)))
        branches = next_branches
        np.testing.assert_allclose(sum(np.linalg.norm(w)**2 for w, *_ in branches), 1, rtol=0, atol=TOL)
        error = float(sum((abs(w.reshape(216, 27))**2)[~valid].sum() for w, *_ in branches))
        mismatch.append(round(error, 12))
    desired_flux = (1+direction,) * 3
    tagged, restored, round_trip, zero_link = 0., 0., 0., 0.
    records = []
    for wave, mark, x, tape in branches:
        moved = wave[3:, :3, :3, *desired_flux]
        probability = np.linalg.norm(moved)**2
        matched = np.linalg.norm(np.tensordot(x.conj(), moved, axes=(0, 0)))**2
        if probability > TOL:
            assert mark == 8
        round_trip += probability
        tagged += matched
        restored += np.linalg.norm(wave[3:, :3, :3])**2
        zero_link += np.linalg.norm(wave[3:, :3, :3, 1, 1, 1])**2
        records.append([list(tape), round(float(probability), 12), round(float(matched), 12)])
    return {"return_to_source": round(float(restored), 12),
            "return_with_zero_link_displacement": round(float(zero_link), 12),
            "return_with_oriented_face_displacement": round(float(round_trip), 12),
            "return_with_oriented_face_displacement_and_original_x": round(float(tagged), 12),
            "Gauss_mismatch_by_appointment": mismatch, "whole_parity_word_face_and_x_reads": records}


def counts_and_field(rows, links):
    column = "return_with_oriented_face_displacement_and_original_x"
    probabilities = [row["results"][arm][column] for row in rows for arm in row["results"]]
    scale = 2**17
    reads = [np.random.default_rng(seed).binomial(scale, probabilities) for seed in (6396870, 6396871)]
    radius = sqrt(log(4*len(probabilities)/.01)/(2*scale))
    assert np.max(abs(np.asarray(reads)/scale-probabilities)) < radius
    field = links.sum(axis=0)
    # The Coulomb term is a gradient, so its cross term against this
    # divergence-free cycle vanishes. This is electric energy only.
    labels = lean_labels(cell())
    boundary, _, cycle = geometry(labels)
    load = np.eye(12)[8] - 1/12
    coulomb = boundary.T @ np.linalg.solve(boundary @ boundary.T + np.ones((12, 12))/12, load)
    np.testing.assert_allclose(coulomb @ field, 0, atol=TOL)
    energy_increase = []
    for orientation in (1, -1):
        electric = coulomb + orientation*field
        np.testing.assert_allclose(boundary @ electric, load, atol=TOL)
        energy_increase.append(float((electric @ electric - coulomb @ coulomb)/2))
    np.testing.assert_allclose(energy_increase, [1.5, 1.5], atol=TOL, rtol=0)
    assert cycle @ field == 3
    return {"probabilities_row_then_arm": probabilities,
            "two_banks": [r.tolist() for r in reads], "trials_each": scale,
            "simultaneous_99_radius": round(radius, 12),
            "face_projection_units_forward_reverse": [3, -3],
            "electric_norm_energy_over_identical_final_coulomb_load": [1.5, 1.5]}


def run():
    panels, archive = archive_panels()
    source_unit = charge_readout(panels[1][2][0, :, 0])
    assert source_unit["source_minus_clear_reference_coulomb_units"] == 1
    links, rhs, divergence = graph_meters()
    permutations = visit_permutations()
    rows = []
    for day, direction, incoming, visits in panels:
        row = {"sweep": day, "direction": direction, "three_booked_bytes":
               [byte for j, byte in visits if j < 30 and lab.law.LABELLING[j] in EDGES], "results": {}}
        for name, arm, stock in (("ordinary", "ordinary", "x"), ("dressed", "dressed", "x"),
                                 ("bare", "bare", "x"), ("stopped", "stopped", "x"),
                                 ("different_orbital", "dressed", "y"), ("blank", "dressed", "blank")):
            result = branch_instrument(incoming, visits, direction, arm, stock, permutations, rhs, divergence)
            expected = .125 if name in ("dressed", "different_orbital") else 0
            assert result["return_with_oriented_face_displacement"] == expected
            assert result["return_with_oriented_face_displacement_and_original_x"] == (.125 if name == "dressed" else 0)
            if name == "bare":
                assert result["Gauss_mismatch_by_appointment"][0] == .5
            else:
                assert max(result["Gauss_mismatch_by_appointment"]) == 0
            row["results"][name] = result
        rows.append(row)
    return {"owner_row": lab.ROWS[0], "triangle_ports": list(PORTS), "ordinary_archive": archive,
            "Coulomb_source_unit": source_unit, "panels": rows, "independent_readout": counts_and_field(rows, links)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Persistent X loop receipt differs from replay")
    print("Verified the native tape, same-load closed-loop read, original X tag and all controls.")
