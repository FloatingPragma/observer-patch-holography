"""Read the charge carried by the four-handoff ordinary material response."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

from ....electric import CHARGE_THIRDS, repair_terms
from ...row_30 import sharp_material_disturbance as transit

HERE = Path(__file__).resolve().parent
LOAD = (0, 1, 1, 1, 1, 1, 2)


def local_control():
    # Derive the transport rule from the registered seven labels, including every held
    # initial seam flux. A flux offset changes what the seam reads; nothing here calls it p.
    tested = 0
    for high in range(7):
        for low in range(7):
            if LOAD[high] != LOAD[low]+1:
                continue
            for peer in range(7):
                expected_hop = (LOAD[high], LOAD[peer]) in ((1, 2), (2, 0))
                for flux in (0, -3, 3):
                    stages = []
                    for before in (high, low):
                        terms = repair_terms(before, peer, flux)
                        assert all(t.flux - flux == CHARGE_THIRDS[t.left] - CHARGE_THIRDS[before]
                                   for t in terms)
                        outcomes = {(LOAD[t.left], LOAD[t.right]) for t in terms}
                        assert len(outcomes) == 1
                        stages.append(outcomes.pop())
                    diff = tuple(a-b for a, b in zip(*stages))
                    assert diff == ((0, 1) if expected_hop else (1, 0))
                    tested += 1
    return tested


def charge(raw, receiver, end):
    return struct.unpack("8b", bytes.fromhex(raw[str(receiver)]["electric_hex"]))[6 if end else 5]


def run(path):
    receipt = json.loads(transit.RECEIPT.read_bytes())
    cells = receipt["cells"]
    if path:
        assert transit.project(path)["cells"] == cells
    events = transit.replay(lambda address: cells[str(address)])
    assert events == receipt["readings"]
    route = []
    flags = []
    for event in events:
        strict_a, strict_b = [abs(x-y) == 2 for x,y in (event["sham_before"], event["changed_before"])]
        if strict_a != strict_b:
            route.append(event["holder_before"])
            flags.append([event["rank"], strict_a, strict_b])
    route.append(events[-1]["holder_before"])
    a,b,c,d,e = route
    # Only ranks 8 and 21 form a new pair in the vacancy replica. Other bookings are quiet
    # for an already formed single. Sum squared amplitudes of all distinguishable collar words.
    distribution = {}
    for left in repair_terms(0, 6, 0):
        for right in repair_terms(0, 6, 0):
            charges = tuple(CHARGE_THIRDS[k] for k in (left.left,left.right,right.left,right.right,0))
            w = Fraction(str(abs(left.amplitude * right.amplitude)**2))
            distribution[charges] = distribution.get(charges, Fraction()) + w
    sham = [charge(cells, i, True) for i in route]
    removed = -charge(cells, a, False)
    alternatives = []
    for qs, rate in sorted(distribution.items()):
        delta = [q-s for q,s in zip(qs,sham,strict=True)]
        assert sum(delta) == removed and delta[-1] == 3 and sum(delta[:-1]) == -4
        alternatives.append({"probability":str(rate),"change_thirds_along_path":delta})
    assert sum(distribution.values()) == 1
    # Held end: the original rank-22 flux is +3 at the sending double and -3 at its
    # vacant peer. Changing that double to a single makes the comparison quiet; the peer
    # remains vacant. Predict the receiver charge before opening its settled-charge field.
    fourth = [x for x in events if x["rank"] == flags[-1][0]][0]
    assert fourth["peer"] == e and fourth["sham_before"] == [2,0] and fourth["changed_before"] == [1,0]
    held_change = fourth["archived_sham_flux_thirds"]
    assert held_change == charge(cells,e,False) - charge(cells,e,True)
    return {"release":transit.RELEASE, "archived_projection_sha256":sha256(transit.RECEIPT.read_bytes()).hexdigest(),
            "release_manifest_sha256":transit.MANIFESTS, "owners_on_route":route,
            "service_rank_sham_strict_intervention_strict":flags, "sham_settled_charges_thirds":sham,
            "route_charge_change_thirds":removed, "held_receiver_charge_change_thirds":held_change,
            "charge_change_left_at_other_four_owners_thirds":removed-held_change,
            "sharp_charge_alternatives":alternatives, "ordered_label_and_flux_comparisons":local_control(),
            "initial_flux_controls_thirds":[0,-3,3], "settled_single_background_one_missing_load_hops":0}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, help="independently reacquire the twelve projected owners from the archive")
    p.add_argument("--check",action="store_true")
    args=p.parse_args()
    result=json.dumps(run(args.run), indent=2)+"\n"
    if args.check:
        if result != (HERE/"readings.json").read_text():
            raise ValueError("Receipt changed")
    else:
        (HERE/"readings.json").write_text(result)
