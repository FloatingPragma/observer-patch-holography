"""Check the next signed-charge receiver after each passive central gateway date."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.archive_colour_families import measure as archive
from ....row_22.lean_10m_evidence.collective_readout import recorded_owners
from ....row_29.lean_10m_evidence.shared_polarimeter import booked_words, port_frames, reciprocal


OUT = Path(__file__).with_name("neutral-current.json")
PHASE_RESOLUTION = 1e-8  # Numerical equality of model rotations, in radians.
Q = np.diag([0., 0., 0., 1., 1., 1.])


def single_sweep_angles(frames):
    before = np.concatenate(([np.eye(3)], frames[:-1]))
    rotations = frames @ before.transpose(0, 2, 1)
    cosine = (np.trace(rotations, axis1=1, axis2=2) - 1) / 2
    sine = np.linalg.norm(rotations - rotations.transpose(0, 2, 1), axis=(1, 2)) / np.sqrt(8)
    return np.arctan2(sine, cosine)


def compare_link(center, slot, peer, peer_port, back):
    port, pair = center["gateways"][slot]
    source = port_frames(center, port)
    receiver = port_frames(peer, peer_port)
    gaps = np.abs(single_sweep_angles(source) - single_sweep_angles(receiver))
    source_bank = booked_words(center)[:, 30 + slot]
    peer_bank = booked_words(peer)
    np.testing.assert_array_equal(source_bank, peer_bank[:, 30 + back])
    owner, peer_owner = int(center["owner"]), int(peer["owner"])
    lower, lower_slot = (owner, slot) if owner < peer_owner else (peer_owner, back)
    draw = sim.wide_draws(202)
    contact_seams = [i for i, edge in enumerate(law.LABELLING) if peer_port in edge]
    # Independently calibrated sector meter: check both first-contact seams,
    # at every count, before enrolling dates and reading their signed records.
    for seam in {contact_seams[0], contact_seams[-1]}:
        for k in range(sim.SHOTS + 1):
            gate = sim.rotation(*law.LABELLING[seam], k)
            np.testing.assert_allclose(gate.conj().T @ Q @ gate, Q, atol=1e-13, rtol=0)
    enrolled, matched = Counter(), Counter()
    bits_checked = 0
    minus_clicks = 0
    for date, byte in enumerate(source_bank):
        overlap = float(source[date, :, 0] @ receiver[date, :, 0])
        uniforms = draw(date, sim.EXTERNAL, lower_slot, (lower,), sim.SHOTS)[0]
        mask = np.packbits(uniforms < (1 - overlap ** 2) / 2, bitorder="little")[0]
        np.testing.assert_equal(mask, byte)
        next_date = date + 1
        if next_date == len(source_bank):
            kind = "no_following_date"
        else:
            seam = contact_seams[0 if next_date % 2 == 0 else -1]
            p, q = law.LABELLING[seam]
            partner = p if q == peer_port else q
            kind = "marked_partner" if peer["sector_word"] & (1 << partner) else "clear_partner"
            if kind == "marked_partner":
                # A mixed-sector sign is fair for every orbital of the incoming clear offer.
                fresh = draw(next_date, sim.INTERNAL, seam, (peer_owner,), sim.SHOTS)[0]
                np.testing.assert_equal(np.packbits(fresh < .5, bitorder="little")[0], peer_bank[next_date, seam])
                minus_clicks += int(peer_bank[next_date, seam]).bit_count()
                bits_checked += sim.SHOTS
        enrolled[kind] += 1
        if gaps[date] <= PHASE_RESOLUTION:
            matched[kind] += 1
    return {
        "center_and_peer_ports": [port, peer_port], "peer_row": peer["reported_row"],
        "booked_pair": pair, "gateway_dates": len(source_bank), "gateway_sign_bits_checked": sim.SHOTS * len(source_bank),
        "first_following_contact": dict(enrolled),
        "equal_sweep_phase_by_contact": {k: matched[k] for k in enrolled},
        "dates_with_phase_difference_at_most_rad": {str(tol): int((gaps <= tol).sum())
                                                     for tol in (PHASE_RESOLUTION, .001, .01)},
        "minimum_absolute_sweep_phase_difference_rad": round(float(gaps.min()), 12),
        "mixed_contact_original_sign_bits_checked": bits_checked, "mixed_contact_minus_clicks": minus_clicks,
        "ordinary_signed_charge_exchange_probability": 0,
    }


def retained_reference():
    # Basis 0,1 are distinct clear orbitals. Basis 3 is a marked reference.
    # Inverse posted local frames define the read axes at each intervention.
    def read(donor):
        offered = np.zeros((6, 6, 6))
        offered[donor, 1, 3] = 1
        changed, tagged = [], []
        for first in (1, -1):
            at_gateway = (offered + first * offered.swapaxes(0, 1)) / 2
            for second in (1, -1):
                after = (at_gateway + second * at_gateway.swapaxes(1, 2)) / 2
                changed.append(float(np.sum(abs(after[:, 3:, :3])**2)))
                tagged.append(float(abs(after[1, 3, 0])**2))
        return [sum(changed), sum(tagged)]

    source, blank = read(0), read(1)
    np.testing.assert_allclose([source, blank], [[.5, .25], [.5, 0]], rtol=0, atol=1e-14)
    return {"prepared_distinct_donor": source, "matched_host_blank": blank,
            "columns": ["probability_receiver_gains_one_and_partner_loses_one",
                        "probability_of_same_exchange_with_original_donor_orbital_at_partner"]}


def evaluate():
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    links = []
    for slot, (port, pair) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, peer_port, back = reciprocal(center, slot, peers)
        if peer["sector_word"] & (1 << peer_port):
            continue
        for k in range(sim.SHOTS + 1):
            np.testing.assert_allclose(sim.rotation(*pair, k), np.eye(6), rtol=0, atol=1e-14)
        archive.replay_owner(peer)
        links.append(compare_link(center, slot, peer, peer_port, back))
    assert len(links) == 2
    return {"archive": json.loads(archive.RUN.read_text())["archive"]["prefix"],
            "observer_bank_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
            "center_row": center["reported_row"], "equality_resolution_rad": PHASE_RESOLUTION,
            "links": links, "retained_two_contact_control": retained_reference()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = evaluate()
    if args.write:
        OUT.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    elif receipt != json.loads(OUT.read_text()):
        raise SystemExit("Neutral-current result differs from the saved receipt")
    else:
        print("Verified the two complete gateway banks, first partner contacts, clock matches and retained-orbital control.")
