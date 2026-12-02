"""Compare post-formation services with no-birth singles and native vacancies."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import LOADS, charged_write
from ...v3.thermal_probes.work.work_probe import observed
from .core_bookings import HERE, INPUT, INPUT_SHA256, SOURCE_RADIUS, layers, level202_rows, require
from .herald import quiet_return


@cache
def collar(own, peer):
    """Exact reduced coin and signed contrast for every stock and its spectators."""
    basis = [(a,b) for a,b in product(range(len(LOADS)), repeat=2)
             if (LOADS[a], LOADS[b]) == (own, peer)]
    columns = []
    for a,b in basis:
        matrix = sp.zeros(2, len(LOADS)**2)
        for (coin, difference, left, right), value in charged_write(a,b).items():
            require(difference == own-peer, "Incorrect written contrast")
            matrix[coin, left*len(LOADS)+right] = value
        columns.append(matrix)
    # Tracing out the stocks on every input matrix unit certifies the entire
    # reduced collar, also for a mixed stock or one entangled with a reference.
    reduced = columns[0] * columns[0].H
    for i, first in enumerate(columns):
        for j, second in enumerate(columns):
            require(first * second.H == (reduced if i == j else sp.zeros(2)),
                    "Staged collar depends on the carried code")
    x_plus = sp.ones(2)/2
    purity = sp.trace(reduced*reduced)
    require(purity in (sp.S.Half, 1), "Unexpected coin spectrum")
    return {"signed_contrast": own-peer, "strict_guard": int(abs(own-peer) == 2),
            "staged_coin_X_plus": str(sp.trace(x_plus*reduced)),
            "staged_coin_entropy_bits": int(purity == sp.S.Half)}


def exact_backgrounds(histories, source_events, load):
    # Count all originally unformed sites at this load in the fixed ball
    # with one earlier service and exactly these two later ranks and peer loads.
    signature = [(e[0], e[3]) for e in source_events]
    matched = []
    for owner, (initial, final, events) in histories.items():
        if initial == final == load and len(events) == 3 and all(e[4] == 0 for e in events):
            if [(e[0],e[3]) for e in events[1:]] == signature:
                matched.append(owner)
    require(matched, "No native background with two matched later services")
    first = min(matched)
    return {"matching_stations": len(matched), "example_offset": first,
            "example_later_receipts": [list(e) for e in histories[first][2][1:]],
            "staged_collars": [collar(load, e[3]) for e in source_events]}


def run(material):
    require(sha256(INPUT.read_bytes()).hexdigest() == INPUT_SHA256, "Unexpected native receipt")
    archive = json.loads(INPUT.read_text())
    raw = level202_rows(material, archive)
    def reader(offset):
        return raw(np.uint64(offset))
    history = observed(reader)
    core = json.loads((HERE/"core-bookings.json").read_text())
    owners = set.union(*layers(reader, [core["center_offset"]], SOURCE_RADIUS))
    require(len(owners) == core["stations_in_source_ball"], "Source mask differs")
    histories = {owner:history(owner) for owner in owners}
    require(quiet_return() == 47, "Quiet restoration changed")
    result = []
    for birth in core["selected_pairs"]:
        root, partner = birth["endpoints"]
        rank = birth["formation_rank"]
        events, partners = (histories[x][2] for x in (root,partner))
        require(events[0] == (rank, partner, *birth["formation_loads"], 1)
                and partners[0] == (rank, root, *reversed(birth["formation_loads"]), 1),
                "The birth was not the first accepted comparison for both sites")
        later = events[1:]
        require(len(later) == len(partners[1:]) == 2 and
                all(e[2] == 1 and e[4] == 0 for e in [*later,*partners[1:]]),
                "Unexpected subsequent material change")
        # Same-site counterfactual: sharp (1,1) at the birth, same ballot and
        # enrolled offers. No earlier service touched either stock. Afterwards
        # all loads agree, so the later sharp records agree by induction.
        charged = [collar(1,e[3]) for e in later]
        tag_only = exact_backgrounds(histories, later, 1)
        require(charged == tag_only["staged_collars"], "Unformed single has different collar")
        result.append({
            "offset_candidate_then_partner": [root,partner], "birth_rank": rank,
            "actual_candidate_birth_collar": collar(*birth["formation_loads"]),
            "same_sites_two_initial_singles_birth_collar": collar(1,1),
            "candidate_post_birth_records_rank_peer_own_peer_decision": [list(e) for e in later],
            "tagged_lower_upper_and_same_site_no_birth_post_collars": charged,
            "post_birth_counts_per_candidate_in_each_arm": {"services": 2, "quiet_unwrites": 2,
                                                           "strict_writes": 0, "endpoint_load_changes": 0},
            "native_unformed_single": tag_only, "native_vacancy": exact_backgrounds(histories, later, 0),
            "reported_elapsed_proper_time_for_these_services": None,
        })
    return {"law": core["release"], "source_manifest_sha256": INPUT_SHA256,
            "radius": SOURCE_RADIUS, "background_stations_examined": len(owners),
            "native_address_offset_base": core["native_address_offset_base"],
            "arms": result,
            "readout": "Primary sharp receipts are archived. The staged-collar X probability is an exact diagnostic on a fresh copy for each contact, before unwrite. Both the coin density and the signed contrast are independent of internal stock within each verified load sector. An upper or lower early partner tag has the same two later candidate collars.",
            "positive_control": "At birth both orientations of the actual complementary pair fire the strict guard with probability one and retain signed contrast +2 or -2. Substituting two initially single stocks with identical enrollment gives signed contrast zero, quiet guard and unwrite. After this first service their sharp trajectories agree.",
            "counts_scope": "A quiet contact commits reciprocal sharp receipts, stages a comparison and restores the stock. The certified material return is the identity on the entire quiet subspace including spectators. Tracing its temporary coin can give one bit of entropy. The coherent unwrite uses the retained stocks and supplies no heat or irreversible reset measurement. Tape entries, energy paid per service and proper duration are different observer quantities.",
            "energy_and_time": "For these two services per candidate the excess number of strict writes, quiet unwrites or changed loads over same-site unformed singles is zero. Peak collar entropy can also occur at a vacancy and depends on the neighboring load. The dependency ranks order the receipts. The sample contains neither a proper-time series of repeated repairs nor a calorimeter reading per operation; no rest energy follows."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.material)
    if args.verify:
        require(result == json.loads((HERE/"maintenance.json").read_text()), "Maintenance receipt differs")
        print("Post-formation maintenance comparison verified")
    else:
        print(json.dumps(result, indent=2))
