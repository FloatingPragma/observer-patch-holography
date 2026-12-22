"""Read source work, signed flux and pickup work on the archived return geometry."""

import argparse
from collections import deque
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import cell
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from .....row_20.comparison_green.instrument import lean_labels
from ...lepton_search.dressed_flux.__main__ import geometry
from ..closed_return.__main__ import enroll
from ..coherent_optical_work.__main__ import read_archive
from ..sourced_field_capture.__main__ import FACES, LOAD_STEP, STEP, TOL, field_read


OUT = Path(__file__).with_name("receipt.json")
SOURCE = (7_961_447, 10)
PICKUP = (7_961_450, 8)


def local_path(start, end):
    queue = deque([(start,)])
    seen = {start}
    while queue:
        path = queue.popleft()
        if path[-1] == end:
            return path
        for port in range(12):
            if port not in seen and tuple(sorted((port, path[-1]))) in law.LABELLING:
                seen.add(port)
                queue.append((*path, port))
    raise ValueError("The booked ports belong to disconnected local carriers")


def circuit_carrier(topology, cycle, orientations):
    """Glue the original triangular cells at the enrolled gateway ports."""
    owners, links = topology["enrolled_owners"], topology["enrolled_links"]
    gateways = []
    for index, direction in zip(cycle, orientations, strict=True):
        a, b, _, _, p, q, _ = links[index]
        gateways.append(((a, p), (b, q))[::direction])
    sites = {a: i for i, ((a, _), _) in enumerate(gateways)}
    local_boundary, local_curl, _ = geometry(lean_labels(cell()))
    count = len(sites)
    internal_width = local_boundary.shape[1]
    gateway_start = count * internal_width
    boundary = np.zeros((12 * count, gateway_start + count), dtype=int)
    boundary[:, :gateway_start] = np.kron(np.eye(count, dtype=int), local_boundary)
    curl = np.zeros((len(FACES) * count, gateway_start + count), dtype=int)
    curl[:, :gateway_start] = np.kron(np.eye(count, dtype=int), local_curl)
    spanning = np.zeros(boundary.shape[1], dtype=int)
    addresses = []
    for index, ((owner, out_port), (peer, peer_port)) in enumerate(gateways):
        (previous_owner, in_port) = gateways[index - 1][1]
        assert previous_owner == owner
        site = sites[owner]
        edge = gateway_start + index
        boundary[12 * site + out_port, edge] = -1
        boundary[12 * sites[peer] + peer_port, edge] = 1
        spanning[edge] = 1
        path = local_path(in_port, out_port)
        addresses.append({"owner": owners[owner]["row"], "internal_port_path": path,
                          "gateway": [[owners[owner]["row"], out_port], [owners[peer]["row"], peer_port]]})
        for u, v in zip(path[:-1], path[1:], strict=True):
            seam = law.LABELLING.index(tuple(sorted((u, v))))
            spanning[site * internal_width + seam] = 1 if u < v else -1

    np.testing.assert_array_equal(boundary @ curl.T, 0)
    np.testing.assert_array_equal(boundary @ spanning, 0)
    # The six-cell graph has a single cycle beyond the local cycle spaces.
    boundary_rank = np.linalg.matrix_rank(boundary)
    local_rank = np.linalg.matrix_rank(curl)
    expanded = np.vstack((curl, spanning))
    assert boundary_rank == 12 * count - 1
    assert np.linalg.matrix_rank(expanded) == local_rank + 1 == boundary.shape[1] - boundary_rank

    modes, faces = [], []
    for row, port in (SOURCE, PICKUP):
        site = next(i for owner, i in sites.items() if owners[owner]["row"] == row)
        index = next(i for i, face in enumerate(FACES)
                     if port in face and curl[site * len(FACES) + i] @ spanning)
        modes.append(curl[site * len(FACES) + index])
        faces.append({"owner": row, "gateway_port": port, "face_ports": list(FACES[index])})
        # Verify local support across the entire owner seam set.
        local_seams = np.zeros(boundary.shape[1], dtype=bool)
        local_seams[site * internal_width:(site + 1) * internal_width] = True
        np.testing.assert_array_equal(curl[:, local_seams].T @ curl[:, ~local_seams], 0)
    return boundary, curl, expanded, modes, {"cycle": addresses, "local_faces": faces,
                                              "spanning_face_seams": int(np.count_nonzero(spanning))}


def comparison(boundary, local_curl, expanded_curl, modes):
    source, pickup = modes
    drive = source / np.linalg.norm(source)
    meter = pickup / np.linalg.norm(pickup)
    reads, courant = {}, {}
    for topology, curl, controls in (
        ("local_faces", local_curl, (("source_on", 1., LOAD_STEP),)),
        ("spanning_face", expanded_curl, (("source_on", 1., LOAD_STEP),
         ("reverse_source", -1., LOAD_STEP), ("vacuum", 0., LOAD_STEP),
         ("parked_pickup", 1., None), ("early_pickup", 1., 2))),
    ):
        courant[topology] = float(STEP**2 * np.linalg.eigvalsh(curl @ curl.T)[-1])
        assert courant[topology] < 4
        reads[topology] = {
            name: field_read(boundary, curl, drive, meter, strength, booking)[1]
            for name, strength, booking in controls
        }
    disconnected = reads["local_faces"]["source_on"]
    coupled = reads["spanning_face"]
    assert disconnected["receiver_store_credit"] == 0
    assert disconnected["first_resolved_signed_face_flux_step"] is None
    assert coupled["source_on"]["receiver_store_credit"] > TOL
    np.testing.assert_allclose(
        [disconnected["source_store_debit"], coupled["source_on"]["source_store_debit"]],
        [.5, .5], atol=TOL, rtol=0,
    )
    positive, negative = (coupled[name] for name in ("source_on", "reverse_source"))
    np.testing.assert_allclose(positive["receiver_store_credit"], negative["receiver_store_credit"],
                               atol=TOL, rtol=0)
    np.testing.assert_allclose(positive["receiver_signed_face_flux_at_load"],
                               -negative["receiver_signed_face_flux_at_load"], atol=TOL, rtol=0)
    np.testing.assert_allclose(positive["receiver_store_amplitudes_before_after"][1],
                               -negative["receiver_store_amplitudes_before_after"][1], atol=TOL, rtol=0)
    for name in ("vacuum", "parked_pickup"):
        assert coupled[name]["receiver_store_credit"] == 0
    # The electric midpoint at the first coupled update precedes its
    # integer-appointment circulation read. Keep that timing control.
    early = coupled["early_pickup"]
    assert early["receiver_signed_face_flux_at_load"] == 0
    assert early["receiver_store_credit"] > 0
    # The cross term is measured against the same pair of local meter modes
    # in both arms, with no change to their normalization or preparation.
    cross = [int((curl @ pickup) @ (curl @ source)) for curl in (local_curl, expanded_curl)]
    assert cross[0] == 0 and cross[1] != 0
    return {"field_step_model_units": STEP, "pickup_step": LOAD_STEP, "courant": courant,
            "unnormalized_source_pickup_curl_pairing": cross, "controls": reads}


def run():
    topology, _, cycle, orientations, sectors, _ = enroll()
    assert sectors[2] == (1, 1)
    _, archive = read_archive()
    assert archive["source_and_pickup_rows_ports"] == [list(SOURCE), list(PICKUP)]
    marks = np.diag([0, 0, 0, 1, 1, 1])
    p, q = SOURCE[1], PICKUP[1]
    for count in range(9):
        turn = sim.rotation(p, q, count)
        np.testing.assert_array_equal(marks @ turn, turn @ marks)
    boundary, curl, expanded, modes, addresses = circuit_carrier(topology, cycle, orientations)
    return {"archive": archive, "held_original_appointments": len(archive["held_original_start_lag_word"]),
            "portwise_mark_change_at_each_posted_return": [0, 0],
            "carrier": addresses, "work_and_field": comparison(boundary, curl, expanded, modes)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), allow_nan=False), parse_float=lambda x: round(float(x), 12))
    if args.write:
        OUT.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Cross-owner work differs from the saved observer receipt")
    for label, controls in result["work_and_field"]["controls"].items():
        print(label, controls["source_on"])


if __name__ == "__main__":
    main()
