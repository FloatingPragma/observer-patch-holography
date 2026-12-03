"""Test for two free-flight detector crossings on the released Level 202 repair pair."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from .....coupled.spin_test.archive import choices
from .....thermal_probes.work.work_probe import observed
from ....row_30.cross_level import level202_rows
from ...herald import quiet_return, require, single_pair_laws
from ...staged_motion import OUTCOMES, aperture, write_matrix
from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked, sha256
from ..level202 import CERTIFICATE_SHA, original_certificate, MATERIAL

HERE = Path(__file__).resolve().parent
FOOTPRINT = 4293383343
SHOTS = 8192
CERT_SHA = "7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac"


def tap(matrix, stock, peer, facing, rng):
    """Measure the peer's three-outcome weak register before a quiet unwrite on a fresh copy."""
    pairs, labels, write = matrix
    codes = (stock, peer) if facing == 0 else (peer, stock)
    col = pairs.index(codes)
    initial = sp.eye(len(pairs))[:, col]
    written = write[:, col]
    probabilities, clean = [], []
    for outcome in OUTCOMES:
        cut = written.copy()
        for i, key in enumerate(labels):
            if aperture(key[2 + 1-facing]) != outcome:
                cut[i] = 0
        probability = cut.dot(cut)
        returned = write.H * cut
        require(returned == probability * initial, "Clean component fails to return to original tag")
        probabilities.append(probability)
        clean.append(returned.dot(returned))
    require(sum(probabilities) == 1, "Location outcomes are incomplete")
    joint = [float(weight) for p, c in zip(probabilities, clean, strict=True) for weight in (c, p-c)]
    sampled = rng.multinomial(SHOTS, joint).reshape(3, 2)
    return probabilities, {
        "exact_peer_Z_at_write": dict(zip(OUTCOMES, map(str, probabilities))),
        "exact_clean_return_after_tap": str(sum(clean)),
        "replica_peer_Z_counts": dict(zip(OUTCOMES, map(int, sampled.sum(axis=1)))),
        "replica_clean_returns_after_tap": int(sampled[:, 0].sum()),
    }


def run(cache):
    require(CERTIFICATE_SHA == CERT_SHA, "Unexpected native material release")
    cert = original_certificate()
    files = ("rows.u8", "keys.u64", "neighbors.u32", "core-mask.u8")
    for name in files:
        fetch_checked(cache/name, MATERIAL+name, cert["inputs_sha256"][name])
    read = level202_rows(cache, cert)
    history = observed(read)
    manifest = fetch_checked(cache/"catalogue.json", FAMILIES+"catalogue.json", CATALOGUE_SHA)
    info = json.loads(manifest.read_text())["files"]["l202-receipts.csv.gz"]
    path = fetch_checked(cache/"l202-receipts.csv.gz", info["url"], info["sha256"])
    with gzip.open(path, "rt") as stream:
        selected = [r for r in csv.DictReader(stream) if int(r["component_id"]) == FOOTPRINT]
    require(len(selected) == 1, "Expected one original booked receipt for the footprint")
    receipt = selected[0]
    source, partner, receiver = (int(receipt[name+"_offset"]) for name in ("source", "partner", "receiver"))
    source_ports, row = read(source)
    recv_ports, recv = read(receiver)
    require(row[2] == 2 and row[22] == 1 and row[47] == 1 and
            source_ports[row[3]] == partner and source_ports[row[23]] == receiver and
            recv_ports[int(receipt["receiver_slot"])] == source, "Booked route differs")
    inbox = int(recv[37 + int(receipt["receiver_slot"])])
    require(inbox == int(receipt["incoming_byte"]) and
            int(row[36]) == int(receipt["corrected_active"]) + 2*int(receipt["corrected_partner"]),
            "Native detector or third observer's copy differs")
    formation = history(source)[2][0]
    require(formation == (1, partner, 2, 0, 1) and history(partner)[2][0] == (1, source, 0, 2, 1),
            "Native facing formation differs")
    require(single_pair_laws((DOUBLE, VACANT))["formed"] ==
            sp.Matrix([[0,1,0], [1,0,0], [0,0,0]])/2, "Independent original-partner Z tag changed")
    require(quiet_return() == 47, "Completed native quiet operation fails identity")
    matrix = write_matrix()
    taps = []
    for site in (source, partner):
        for rank, peer, own_load, peer_load, decision in history(site)[2][1:]:
            require(decision == 0 and own_load == 1, "Nonquiet later service")
            peer_events = history(peer)[2]
            require(all(not e[4] for e in peer_events if e[0] < rank), "Peer has already formed another pair")
            basis = int(choices(cert["base_seed"], np.array([peer], dtype=np.uint64), 1, 7)[0])
            require(LOADS[basis] == peer_load, "Replayed independent peer preparation differs")
            ballot = lambda s: int.from_bytes(read(s)[1][14:22].tobytes(), "little")
            facing = int((ballot(site), site) > (ballot(peer), peer))
            observed_arms, lower = {}, {}
            for h, stock in (("opposite_end_upper", WEAK_DOWN), ("opposite_end_lower", WEAK_UP)):
                rng = np.random.default_rng(np.random.SeedSequence([2026120217, rank, stock]))
                p, observed_arms[h] = tap(matrix, stock, basis, facing, rng)
                lower[h] = p[OUTCOMES.index("lower")]
            contrast = lower["opposite_end_upper"]-lower["opposite_end_lower"]
            require(contrast == (0 if own_load == peer_load else sp.S.Half), "Staged tag contrast differs")
            taps.append({"tagged_end": site, "peer": peer, "rank": rank, "pre_service_loads": [own_load, peer_load],
                         "independent_peer_initial_basis": basis, "added_mid_write_detector": observed_arms,
                         "exact_mid_write_peer_lower_herald_contrast": str(contrast),
                         "exact_peer_lower_herald_contrast_after_untapped_complete_service": "0",
                         "exact_home_lower_herald_contrast_after_untapped_complete_service": "1",
                         "peer_subsequent_original_strict_formations": [
                             {"rank": d, "partner": neighbour} for d, neighbour, _, _, formed in peer_events
                             if d > rank and formed]})
    exposures = [int.from_bytes(row[i:i+2].tobytes(), "little") for i in (40, 42)]
    require([t["rank"] for t in taps] == [2, 3, 4] and exposures == [98, 182], "Release history differs")
    return {"law": cert["release"], "board": "l202", "component": FOOTPRINT,
            "checksums": {"material_certificate": CERT_SHA, "catalogue": CATALOGUE_SHA,
                          "original_receipts": info["sha256"], **{n: cert["inputs_sha256"][n] for n in files}},
            "original_formation": {"rank": 1, "source": source, "partner": partner,
                                   "weak_Z_herald_probabilities": {"lower_upper": "1/2", "upper_lower": "1/2"}},
            "source_partner_heralds_and_taps": taps, "replicas_per_arm_and_contact": SHOTS,
            "original_booked_terminal": {"one_link_receiver": receiver, "source_slot": int(row[23]),
                                         "receiver_slot": int(receipt["receiver_slot"]), "chart": int(row[24]),
                                         "word": int(row[29]), "active_axis": receipt["active_axis"],
                                         "partner_axis": receipt["partner_axis"], "corrected_joint_word": int(row[36]),
                                         "receiver_inbox_byte": inbox, "sender_clock_quadratures": int(row[33]),
                                         "raw_and_chart_corrected_comparator_exposures": exposures},
            "complete_quiet_basis_columns_verified": 47, "untapped_free_interstation_tag_crossings": 0,
            "independently_timed_free_flight_distances": [], "independent_free_tag_speeds": [],
            "free_tag_energy_increment": None, "two_speed_rest_energy": None,
            "interpretation": "Archived service ranks order local contacts. The added mid-write observations "
                              "are fresh matched Z-herald replicas. The untapped complete returns preserve "
                              "the tag at the initial endpoint in all three contacts. The single terminal "
                              "stock route is a commanded reservation. Its two exposure registers belong "
                              "to raw and chart-corrected comparisons on different preparations. "
                              "They do not give successive time-of-flight crossings or an energy difference."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("/tmp/oph-defect-catalogue/l202"))
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.cache), indent=2) + "\n"
    path = HERE/"native-release.json"
    if args.verify:
        require(path.read_text() == result, "Native tag release receipt differs")
        print("Verified original route, three completed services and all six matched mid-write detector arms.")
    else:
        path.write_text(result)
