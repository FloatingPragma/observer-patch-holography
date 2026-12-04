"""Test which later quiet contacts fix the born charge using independent local spectra."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import LOADS
from ...row_02.electric_localization.measure import digest, readings, require
from ....electric import CHARGE_THIRDS, repair_terms, swap_term

HERE = Path(__file__).resolve().parent
MANIFEST_SHA256 = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
SINGLE = (1, -3)
SPECTRUM = sorted(set(zip(LOADS, CHARGE_THIRDS, strict=True)))


def home_options(peer, keep_owner_loads):
    """All home readings in this conserved local block, including coincident labels."""
    peer_load, peer_charge = peer
    return sorted({
        left for left in SPECTRUM for right in SPECTRUM
        if left[0] + right[0] == 1 + peer_load
        and left[1] + right[1] == -3 + peer_charge
        and (not keep_owner_loads or (left[0], right[0]) == (1, peer_load))
    })


def schema():
    return {f"{load},{charge}": {
        "contact_load_and_charge_only": home_options((load, charge), False),
        "also_preserve_each_owner_load": home_options((load, charge), True),
    } for load, charge in SPECTRUM}


def matched_source_controls():
    """Compare opposite charge heralds of one birth at a later contact with a lower peer.

    For the half exchange U=(I+iS_E)/sqrt(2), the two real signed-basis
    amplitudes have orthogonal phases. Diagonal sharp-read probabilities are
    the equally weighted mixture even when the two outgoing words coincide.
    """
    lower, upper = 5, 4
    controls = {}
    for arm, incoming in (("born_charge_here", lower), ("born_charge_at_held_partner", upper)):
        quiet, = repair_terms(incoming, lower)
        swapped = swap_term(incoming, lower)
        require(quiet.amplitude == swapped.amplitude == 1, "Expected sharp unit-amplitude columns")
        require(all(term.flux - term.prior_flux == CHARGE_THIRDS[term.left] - CHARGE_THIRDS[incoming]
                    for term in (quiet, swapped)), "Counterfactual charge balance changed")
        readings = {}
        for name, swap_weight in (("native", 0), ("full_exchange", 1), ("coherent_half_exchange", Fraction(1, 2))):
            outcomes = ((quiet, 1 - swap_weight), (swapped, swap_weight))
            readings[name] = [
                str(sum(weight for term, weight in outcomes if getattr(term, side) == lower))
                for side in ("left", "right")
            ]
        controls[arm] = readings
    return controls


def scan(folder):
    manifest = folder / "manifest.json"
    require(digest(manifest) == MANIFEST_SHA256, "Expected the registered Level 202 radius-3000 manifest")
    geometry, receipt, _, data = readings(folder / "material", manifest)
    rows, electric, peers, backs, keys, core = (data[key] for key in (
        "rows.u8", "electric.i8", "neighbors.u32", "reverse.u8", "keys.u64", "core-mask.u8"))
    ranks = rows[:, 8:14].view("<u2")
    formed = np.flatnonzero((core == 1) & (rows[:, 2] == 2) & (electric[:, 6] == -3))
    birth_slot = rows[formed, 3]
    require((birth_slot < 3).all(), "Missing birth gateway")
    partner = peers[formed, birth_slot]
    require((partner < len(core)).all(), "Missing partner")
    home = formed[core[partner] == 1]
    birth_slot = rows[home, 3]
    partner = peers[home, birth_slot]
    back = backs[home, birth_slot]
    rank = ranks[home, birth_slot]
    first = rows[home, 4+birth_slot]
    second = rows[partner, 4+back]
    require(((peers[partner, back] == home) & (rows[partner, 3] == back)
             & (rank == ranks[partner, back]) & (rank > 0) & (rank < 65535)).all(), "Unpaired birth")
    require((((first == 18) & (second == 24)) | ((first == 24) & (second == 18))).all(),
            "Source lacked a native strict double–vacancy comparison")
    require(((rows[home, 1] == 1) & (rows[partner, 1] == 1)
             & (electric[partner, 6] == 0) & (electric[home, birth_slot] == -electric[partner, back])
             & (electric[home, 5] + electric[home, birth_slot] == -3)
             & (electric[partner, 5] + electric[partner, back] == 0)).all(), "Bad sharp charge source")

    counts = Counter()
    histories = np.zeros((len(home), 3), dtype=np.uint8)
    witnesses = {}
    for slot in range(3):
        later = (ranks[home, slot] > rank) & (ranks[home, slot] < 65535)
        indexes = np.flatnonzero(later)
        charged, depth = home[later], ranks[home[later], slot]
        other, other_slot = peers[charged, slot], backs[charged, slot]
        require(((other < len(rows)) & (other_slot < 3)).all(), "Missing later peer")
        word, inverse = rows[charged, 4+slot], rows[other, 4+other_slot]
        load = (word >> 2) & 3
        require(((peers[other, other_slot] == charged) & (ranks[other, other_slot] == depth)
                 & (word == (4*load+1)) & (inverse == 4+load)
                 & (electric[charged, slot] == 0) & (electric[other, other_slot] == 0)).all(),
                "Expected reciprocal quiet receipts with one load at the born aperture and zero current")
        earlier = (ranks[other] > 0) & (ranks[other] < depth[:, None])
        charge = electric[other, 5].astype(int) + np.where(earlier, electric[other, :3], 0).sum(axis=1)
        all_admitted = (ranks[other] > 0) & (ranks[other] < 65535)
        require((electric[other, 5] + np.where(all_admitted, electric[other, :3], 0).sum(axis=1)
                 == electric[other, 6]).all(), "Peer's current history disagrees with its final charge")
        classified = np.zeros(len(charged), dtype=bool)
        for peer in SPECTRUM:
            mask = (load == peer[0]) & (charge == peer[1])
            classified |= mask
            count = int(mask.sum())
            if not count:
                continue
            label = f"{peer[0]},{peer[1]}"
            counts[label] += count
            totals_force = home_options(peer, False) == [SINGLE]
            loads_force = home_options(peer, True) == [SINGLE]
            histories[indexes[mask], 0] += 1
            histories[indexes[mask], 1] += int(totals_force)
            histories[indexes[mask], 2] += int(loads_force)
            i = int(np.flatnonzero(mask)[0])
            witness = dict(home=int(keys[charged[i]]), partner=int(keys[partner[indexes[i]]]),
                           birth_rank=int(rank[indexes[i]]), peer=int(keys[other[i]]),
                           quiet_rank=int(depth[i]), slot=slot, peer_slot=int(other_slot[i]))
            if label not in witnesses or witness["home"] < witnesses[label]["home"]:
                witnesses[label] = witness
        require(classified.all(), "Peer reading lies outside the calibrated native code")
    later_counts = histories[:, 0]
    return {
        "run": "level202-r3000", "release": receipt["release"], "manifest_sha256": MANIFEST_SHA256,
        "reporting_owners": receipt["reported_owners"], "owners_including_halo": geometry["owners"],
        "complete_births": len(home), "peer_load_charge_thirds": dict(sorted(counts.items())),
        "later_charged_home_contacts": int(later_counts.sum()),
        "histories_by_later_contacts": {str(n): int((later_counts == n).sum()) for n in range(3)},
        "all_observed_contacts_force_home_by_totals": int(((later_counts > 0) & (histories[:,1] == later_counts)).sum()),
        "all_observed_contacts_force_home_with_addressed_loads": int(((later_counts > 0) & (histories[:,2] == later_counts)).sum()),
        "allowed_home_spectra": schema(), "example_by_peer": witnesses,
        "opposite_birth_heralds_at_charged_peer": matched_source_controls(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = scan(args.run_directory)
    if args.verify:
        require(json.loads(json.dumps(result)) == json.loads((HERE / "counts.json").read_text()),
                "Release differs from saved charge-sector census")
        print("Native source, reciprocal contacts, local spectra and all cohort counts verified.")
    else:
        print(json.dumps(result, indent=2))
