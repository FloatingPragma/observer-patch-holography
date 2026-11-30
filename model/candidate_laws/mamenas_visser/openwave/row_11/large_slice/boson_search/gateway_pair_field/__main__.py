"""Compare paired local curl terms on the archived optical gateway ring."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ..closed_return.__main__ import enroll
from ..coherent_optical_work.__main__ import read_archive
from ..cross_owner_field.__main__ import PICKUP, SOURCE, circuit_carrier, local_path
from ..sourced_field_capture.__main__ import FACES, LOAD_STEP, STEP, TOL, field_read


RECEIPT = Path(__file__).with_name("receipt.json")


def paired_modes(topology, cycle, routes, curl):
    """Choose each endpoint mode using the recorded gateway port alone."""
    owners = {route["owner"]: index for index, route in enumerate(routes)}
    enrolled = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    induced = {
        index for index, (a, b, *_) in enumerate(links)
        if enrolled[a]["row"] in owners and enrolled[b]["row"] in owners
    }
    assert induced == set(cycle)
    pairs, labels = [], []
    for index, route in enumerate(routes):
        (owner, port), (peer, peer_port) = route["gateway"]
        assert owner == route["owner"] and peer == routes[(index + 1) % len(routes)]["owner"]
        in_port = routes[index - 1]["gateway"][1][1]
        assert tuple(route["internal_port_path"]) == local_path(in_port, port)
        faces = [next(i for i, face in enumerate(FACES) if endpoint in face)
                 for endpoint in (port, peer_port)]
        pairs.append(np.array([curl[owners[row] * len(FACES) + face]
                               for row, face in zip((owner, peer), faces, strict=True)]))
        labels.append([list(FACES[face]) for face in faces])
    return pairs, labels


def field_action(local_curl, pairs, paired):
    """Return a curl factor and an exact integer certificate for twice its Laplacian."""
    additions = []
    for index, pair in enumerate(pairs):
        additions.extend([pair.sum(axis=0)] if index in paired else pair)
    terms = np.array(additions)
    curl = np.vstack((local_curl, terms / np.sqrt(2)))
    twice_laplacian = 2 * local_curl.T @ local_curl + terms.T @ terms
    np.testing.assert_allclose(2 * curl.T @ curl, twice_laplacian, atol=TOL, rtol=0)
    return curl, twice_laplacian


def moments(laplacian, source, pickup):
    """Keep exact moments through the booked load, including zero precursors."""
    matrix = laplacian.astype(object)
    vector = source.astype(object)
    readings = []
    for _ in range(LOAD_STEP):
        readings.append(int(pickup @ vector))
        vector = matrix @ vector
    return readings


def exact_pickup(readings, appointment):
    """Project the free staggered recurrence on the unchanged pickup mode."""
    h = Fraction(str(STEP))
    # p · A is measured on p/√3 and A₂ = −h s/√3.
    previous = [Fraction(0)]
    current = [-h / 3]
    for _ in range(2, appointment + 1):
        following = [Fraction(0)] * (len(current) + 1)
        for order, coefficient in enumerate(current):
            following[order] += 2 * coefficient
            following[order + 1] -= h**2 * coefficient / 2
        for order, coefficient in enumerate(previous):
            following[order] -= coefficient
        older, previous, current = previous, current, following
    flux = sum(a * b for a, b in zip(previous, readings[:len(previous)], strict=True))
    before = sum(a * b for a, b in zip(older, readings[:len(older)], strict=True))
    after = sum(a * b for a, b in zip(current, readings[:len(current)], strict=True))
    midpoint = (before - after) / (2 * h)
    return {"signed_face_flux": flux, "incident_midpoint": midpoint, "store_credit": midpoint**2 / 2}


def measure(boundary, curl, source, pickup, strength, step):
    potential, ledger = field_read(boundary, curl, source, pickup, strength, step)
    gateway_count = boundary.shape[0] // 12
    np.testing.assert_array_equal(potential[:, -gateway_count:], 0)
    ledger["receiver_signed_face_flux_by_appointment"] = (potential[1:-1] @ pickup).tolist()
    return ledger


def run():
    topology, _, cycle, orientations, sectors, _ = enroll()
    _, archive = read_archive()
    boundary, local_curl, expanded, modes, carrier = circuit_carrier(topology, cycle, orientations)
    routes = carrier["cycle"]
    pairs, faces = paired_modes(topology, cycle, routes, local_curl)
    direct, = (i for i, route in enumerate(routes)
               if {tuple(endpoint) for endpoint in route["gateway"]} == {SOURCE, PICKUP})
    assert sectors[direct] == (1, 1)
    path_length = len(routes) + sum(len(route["internal_port_path"]) - 1 for route in routes)
    assert path_length == int(np.count_nonzero(expanded[-1])) == 18

    source, pickup = modes
    drive = source / np.linalg.norm(source)
    meter = pickup / np.linalg.norm(pickup)
    all_pairs = set(range(len(pairs)))
    arms = {}
    reference_diagonal = None
    owner_width = (local_curl.shape[1] - len(routes)) // len(routes)
    for name, active in (
        ("split_every_pair", set()),
        ("pair_every_gateway", all_pairs),
        ("pair_marked_gateway_only", {direct}),
        ("split_marked_gateway_only", all_pairs - {direct}),
    ):
        curl, laplacian = field_action(local_curl, pairs, active)
        np.testing.assert_allclose(boundary @ curl.T, 0, atol=TOL, rtol=0)
        owner_blocks = [slice(i * owner_width, (i + 1) * owner_width) for i in range(len(routes))]
        diagonal = [laplacian[block, block] for block in owner_blocks]
        if reference_diagonal is None:
            reference_diagonal = diagonal
        np.testing.assert_array_equal(diagonal, reference_diagonal)
        courant = float(STEP ** 2 * np.linalg.eigvalsh(laplacian)[-1] / 2)
        assert courant < 4
        moment_reads = moments(laplacian, source, pickup)
        first = next((j for j, value in enumerate(moment_reads) if value), None)
        controls = {"source": measure(boundary, curl, drive, meter, 1., LOAD_STEP)}
        if active == all_pairs:
            assert first is not None and first > 0
            for control, strength, step in (
                ("reverse_source", -1., LOAD_STEP),
                ("vacuum", 0., LOAD_STEP),
                ("parked_pickup", 1., None),
                ("early_pickup", 1., 2),
                ("first_nonzero_midpoint", 1., first + 1),
            ):
                controls[control] = measure(boundary, curl, drive, meter, strength, step)
        exact = exact_pickup(moment_reads, LOAD_STEP)
        np.testing.assert_allclose(
            [controls["source"][key] for key in (
                "receiver_signed_face_flux_at_load", "receiver_incident_electric_midpoint_at_load",
                "receiver_store_credit")],
            list(map(float, exact.values())), atol=TOL, rtol=0,
        )
        arms[name] = {
            "courant": courant,
            "signed_moments_of_twice_laplacian": moment_reads,
            "first_nonzero_moment_order": first,
            "exact_step_11_pickup": {key: str(value) for key, value in exact.items()},
            "controls": controls,
        }
    paired = arms["pair_every_gateway"]["controls"]
    split = arms["split_every_pair"]
    cut = arms["split_marked_gateway_only"]
    assert split["first_nonzero_moment_order"] is None
    assert split["controls"]["source"]["receiver_store_credit"] == 0
    assert paired["source"]["receiver_store_credit"] > TOL
    assert paired["source"]["first_resolved_signed_face_flux_step"] == 5
    assert paired["early_pickup"]["receiver_store_credit"] == 0
    assert paired["first_nonzero_midpoint"]["receiver_signed_face_flux_at_load"] == 0
    assert paired["first_nonzero_midpoint"]["receiver_store_credit"] > TOL
    assert paired["vacuum"]["receiver_store_credit"] == paired["parked_pickup"]["receiver_store_credit"] == 0
    np.testing.assert_allclose(paired["source"]["receiver_store_credit"],
                               paired["reverse_source"]["receiver_store_credit"], atol=TOL, rtol=0)
    np.testing.assert_allclose(paired["source"]["receiver_signed_face_flux_at_load"],
                               -paired["reverse_source"]["receiver_signed_face_flux_at_load"], atol=TOL, rtol=0)
    assert not any(cut["signed_moments_of_twice_laplacian"][:len(routes) - 1])
    return {
        "archive": archive,
        "gateway_pairs": [{"endpoints": route["gateway"], "triangular_modes": label}
                          for route, label in zip(routes, faces, strict=True)],
        "meter_faces": carrier["local_faces"],
        "minimum_connected_gateway_face_seams": path_length,
        "marked_pair_index": direct,
        "field_step": STEP,
        "pickup_appointment": LOAD_STEP,
        "arms": arms,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = json.loads(json.dumps(run(), allow_nan=False), parse_float=lambda value: round(float(value), 12))
    if args.write:
        RECEIPT.write_text(json.dumps(report, separators=(",", ":")) + "\n")
    elif report != json.loads(RECEIPT.read_text()):
        raise SystemExit("Gateway-pair readings differ from the saved receipt")
    for name, arm in report["arms"].items():
        record = arm["controls"]["source"]
        print(name, {key: record[key] for key in ("receiver_store_credit", "receiver_signed_face_flux_at_load",
                                                  "first_resolved_signed_face_flux_step")})


if __name__ == "__main__":
    main()
