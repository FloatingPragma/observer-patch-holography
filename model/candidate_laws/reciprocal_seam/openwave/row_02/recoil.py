"""Measure where a signed internal pulse can be read after the free primary services."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from .herald import quiet_return, require
from .tagged_energy import UP, conditional_endpoint


HERE = Path(__file__).resolve().parent


def pulse_panel(initial):
    _, frame = oriented_cell_frames()
    axis = frame[:, 0]
    axis = axis / sp.sqrt(axis.dot(axis))
    ray = (sp.eye(2) + sum((x*s for x, s in zip(axis, PAULI, strict=True)), sp.zeros(2))) / 2
    require((ray * ray - ray).applyfunc(sp.simplify) == sp.zeros(2), "Invalid port projector")
    # The v3 coupled pulse acts as I + (exp(-i theta)-1) Q on the weak block.
    phase = (sp.sqrt(3) - sp.I) / 2
    x_plus = (sp.eye(2) + PAULI[0]) / 2
    lower = (sp.eye(2) - PAULI[2]) / 2
    states = {}
    records = {}
    for name, z in (("positive", phase), ("negative", sp.conjugate(phase)), ("parked", 1)):
        turn = sp.eye(2) + (z-1) * ray
        rho = (turn * initial * turn.H).applyfunc(sp.simplify)
        states[name] = rho
        p = sp.simplify(sp.trace(x_plus * rho))
        q = sp.simplify(sp.trace(lower * rho))
        records[name] = {"X_plus": str(p), "X_plus_decimal": float(p),
                         "Z_lower": str(q), "Z_lower_decimal": float(q)}
    delta = (states["positive"] - states["negative"]).applyfunc(sp.simplify)
    contrast = sp.simplify(sp.trace(x_plus * delta))
    require(sp.simplify(contrast + axis[1]/2) == 0 and contrast != 0 and sp.trace(delta) == 0,
            "Signed source marker is absent or has the wrong phase")
    require(sp.simplify(sp.trace(lower * delta)) == 0, "The signed comparison changes weak populations")
    return delta, contrast, records


def source_and_receiver(delta):
    """Trace a carried difference through identity and full swap for every spectator matrix unit."""
    weak = (WEAK_UP, WEAK_DOWN)
    dim = len(LOADS)
    carried = sp.zeros(dim)
    for i, a in enumerate(weak):
        for j, b in enumerate(weak):
            carried[a, b] = delta[i, j]
    zero = sp.zeros(dim)
    # The two-site differential is D x |k><l|. The receiver may itself be
    # entangled with a spectator: external coefficients of each |k><l|
    # are arbitrary operators and the calculation is linear in them.
    for swapped in (False, True):
        for k in range(dim):
            for l in range(dim):
                src, recv = sp.zeros(dim), sp.zeros(dim)
                for i in weak:
                    for j in weak:
                        a, b, c, d = (k, i, l, j) if swapped else (i, k, j, l)
                        if b == d:
                            src[a, c] += carried[i, j]
                        if a == c:
                            recv[b, d] += carried[i, j]
                signal = carried if k == l else zero
                require((src, recv) == ((zero, signal) if swapped else (signal, zero)),
                        "Spatial marker failed the local partial-trace test")


def run():
    receipt = HERE / "core-bookings.json"
    core = json.loads(receipt.read_text())
    require(quiet_return() == 47, "Native quiet block changed")
    sites = []
    initial = sp.diag(0, 1)
    for pair in core["selected_pairs"]:
        order = [DOUBLE if value == 2 else VACANT for value in pair["formation_loads"]]
        require(conditional_endpoint(order, UP) == initial, "Upper herald failed to prepare lower")
        candidate, herald = pair["endpoints"]
        contacts = []
        for event in pair["later_contacts_by_endpoint"][0]:
            require(event["rank"] > pair["formation_rank"] and event["own_load"] == 1
                    and event["decision"] == "quiet", "Nonquiet post-herald contact")
            contacts.append({"rank": event["rank"], "peer_offset": event["peer_offset"],
                             "candidate_load": 1, "peer_load": event["peer_load"],
                             "signed_load_crossing": 0, "peer_signed_X_contrast": 0,
                             "native_gateways_moved_by_signed_marker": 0})
        require(len(contacts) == 2, "Expected both subsequent candidate services")
        sites.append({"candidate_offset": candidate, "herald_offset": herald,
                      "formation_rank": pair["formation_rank"], "contacts": contacts,
                      "separate_swap_control_receiver_at_release": contacts[0]["peer_offset"]})

    delta, contrast, panel = pulse_panel(initial)
    source_and_receiver(delta)
    return {
        "level": core["level"], "core_receipt_sha256": sha256(receipt.read_bytes()).hexdigest(),
        "protocol": "On different matched preparations, immediately after an upper herald at birth, apply the registered positive or negative port-zero pi/6 weak pulse, or park. The pulse timing is an added intervention. Read aligned local X, or Z on another copy, after each indicated service or at primary release before terminal booking.",
        "exact_candidate_readings_at_all_tested_cuts": panel,
        "signed_X_plus_definition": "P(X+ | positive) minus P(X+ | negative) at the indicated address. Each group uses the same conditional formation and primary setup.",
        "signed_X_plus_at_candidate": str(contrast), "signed_X_plus_at_candidate_decimal": float(contrast),
        "matched_source_histories": sites,
        "free_spatial_result": "The native quiet return is identity on the single stock and each serviced neighbor within the quiet block. It preserves branch coherences with spectators. At both cuts the candidate retains the full signed contrast. The outside marginal has zero signed contrast, even for correlated spectator backgrounds. Background detector clicks can occur with equal laws in the two arms.",
        "positive_control": {"operation": "In separate release copies add a full stock swap to the first listed peer and read immediately, with aligned analyzers. The receiver compares the same signed X outcomes.",
                             "source_signed_X_plus_after_swap": "0", "receiver_signed_X_plus_after_swap": str(contrast),
                             "native_gateways_moved_by_signed_marker": 1,
                             "neighbor_matrix_units_checked_per_operation": len(LOADS)**2},
        "scope": "The port drive changes internal weak readings and has no calibrated SI momentum. The displacement concerns the observer-readable pulse difference over the recorded primary contacts. This assay cannot identify a momentum kick, proper velocity, inertial mass, or motion of a different effective field.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE / "recoil.json").read_text()), "Recoil receipt differs")
        print("Primary spatial pulse comparison verified")
    else:
        print(json.dumps(result, indent=2))
