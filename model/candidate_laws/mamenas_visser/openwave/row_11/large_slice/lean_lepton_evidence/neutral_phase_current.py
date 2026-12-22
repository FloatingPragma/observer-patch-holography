"""Compare a fresh neutral booking with a phase-tagged current at its next contact."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ..boson_search import photon_routes_replay as routes
from ..boson_search.transverse_coincidence import enrollment


RECEIPT = Path(__file__).with_name("neutral-phase-current.json")
SECOND_BANK = Path(__file__).with_name("neutral-phase-archive.json")
DONOR, RECEIVER = 7961449, 7961444
PAULI = (
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
)
TOL = 2e-12


def booked_arms():
    stock, host, _, turns, booking = enrollment(routes.SOURCE, DONOR, RECEIVER)
    census = json.loads(routes.CENSUS.read_text())
    owners = census["enrolled_owners"]
    index = next(i for i, owner in enumerate(owners) if owner["row"] == RECEIVER)
    peer = owners[index]
    port = booking["receiver_row_port"][1]
    seam = max(i for i, pair in enumerate(law.LABELLING) if port in pair)
    p, q = law.LABELLING[seam]
    partner = q if p == port else p
    assert peer["sector_word"] & (1 << partner)
    assert not peer["sector_word"] & (1 << port)
    # This is the first service on either receiver meter port in reverse order.
    assert all(not {port, partner}.intersection(edge) for edge in law.LABELLING[seam + 1:])
    second_bank = json.loads(SECOND_BANK.read_text())
    archive = json.loads(routes.SOURCE.read_text())
    assert second_bank["s3_uri"] == archive["s3_uri"] and second_bank["etag"] == archive["etag"]
    low, _ = next((lo, hi) for lo, hi in archive["bands"] if lo <= RECEIVER <= hi)
    first = archive["ranges"][f"signs-{low}-1"]["byte_start"]
    held = archive["ranges"][f"signs-{low}-500"]["byte_start"]
    stride, remainder = divmod(held - first, 499)
    assert remainder == 0
    assert second_bank["row"] == RECEIVER and second_bank["sweep"] == 2
    assert second_bank["byte_start"] == first + stride + 33*(RECEIVER - low)
    bank = bytes.fromhex(second_bank["sign_bank_hex"])
    assert len(bank) == second_bank["count"] == 33
    assert sha256(bank).hexdigest() == second_bank["sha256"]
    fresh = sim.wide_draws(202)(1, sim.INTERNAL, seam, (int(peer["address"]),), 8)[0]
    observed = int(np.packbits(fresh < .5, bitorder="little")[0])
    assert observed == bank[seam]

    a = stock - host * np.vdot(host, stock)
    assert np.linalg.norm(a) > TOL
    a /= np.linalg.norm(a)
    b = np.cross(host, a)
    frame = np.stack((a, b, host), axis=1)
    np.testing.assert_allclose(frame.T @ frame, np.eye(3), atol=TOL, rtol=0)
    marked_turns = [sim.rotation(p, q, k) for k in range(9)]
    meter = np.diag([0, 0, 0, 1, 1, 1])
    for gate in marked_turns:
        np.testing.assert_allclose(gate.conj().T @ meter @ gate, meter, atol=TOL, rtol=0)
    booking.update({"first_receiving_seam_following_sweep": [p, q], "marked_partner_port": partner,
                    "original_second_booking_byte": observed, "second_sign_bank_sha256": second_bank["sha256"]})
    return stock, frame, turns, marked_turns, booking


def count_law(probability):
    return np.array([comb(8, k) * probability**k * (1 - probability)**(8-k) for k in range(9)])


def ordinary(offer, host, turns, marked_turns):
    negative = float(np.clip((1 - abs(np.vdot(host, offer))**2) / 2, 0, 1))
    first = count_law(negative)
    second = count_law(.5)
    first_receiver_click = np.array([
        [1 - abs((V[:3, :3] @ U @ host)[0])**2 for V in marked_turns] for U in turns
    ])
    return first, float(first @ first_receiver_click @ second)


def move_axis(wave, turn, axis):
    return np.moveaxis(np.tensordot(turn, wave, axes=(1, axis)), 0, axis)


def retained(frame, first_turn, second_turn, mode):
    # Reference, donor, clear host, marked partner. Only the added controls
    # retain the two independently signed comparison specimens.
    first = np.eye(6, dtype=complex)
    first[:3, :3] = first_turn
    code = frame[:, :2]
    host = frame[:, 2]
    incoming = np.zeros((2, 6, 6, 6), complex)
    launch = code.T if mode == "phase" else np.repeat(host[None, :], 2, axis=0)
    incoming[:, :3, :3, 3] = np.einsum("ij,k->ijk", launch, host) / np.sqrt(2)
    source_host = first_turn @ host
    receiver_code = second_turn[:3, :3] @ first_turn @ code
    joint = np.zeros((4, 4), complex)
    signed_weights = []
    for s in (1, -1):
        shared = (incoming + s * incoming.swapaxes(1, 2)) / 2
        shared = move_axis(move_axis(shared, first, 1), first, 2)
        for t in (1, -1):
            after = (shared + t * shared.swapaxes(2, 3)) / 2
            after = move_axis(move_axis(after, second_turn, 2), second_turn, 3)
            # Joint opposite sector changes, a cooled source and an independent
            # two-quadrature terminal filter on the same branch.
            current = after[:, :3, 3:, :3]
            wave = np.einsum("j,ijkl,la->ika", source_host.conj(), current, receiver_code.conj())
            matrix = wave.transpose(0, 2, 1).reshape(4, 3)
            joint += matrix @ matrix.conj().T
            signed_weights.append(float(np.linalg.norm(matrix)**2))
            np.testing.assert_allclose(np.linalg.norm(after[:, :, 3:, :3])**2,
                                       np.linalg.norm(shared)**2 / 4, atol=TOL, rtol=0)
            # Load is read independently of the orbital label.
            np.testing.assert_allclose(np.linalg.norm(after[:, :, :3, 3:])**2 +
                                       np.linalg.norm(after[:, :, 3:, :3])**2, np.linalg.norm(shared)**2 / 2,
                                       atol=TOL, rtol=0)
    return joint, signed_weights


def read_joint(joint):
    accept = float(joint.trace().real)
    if accept <= TOL:
        return {"tagged_current_probability": 0., "matched_reference_fidelity": None,
                "same_quadrature_probabilities_pp_pm_mp_mm": None}
    laws = []
    correlations = []
    for axis in PAULI:
        probs = [
            float(np.trace(joint @ np.kron(np.eye(2) + a * axis, np.eye(2) + b * axis)).real / 4)
            for a, b in ((1, 1), (1, -1), (-1, 1), (-1, -1))
        ]
        laws.append(np.round(probs, 12).tolist())
        correlations.append((probs[0] - probs[1] - probs[2] + probs[3]) / accept)
    fidelity = (1 + correlations[0] - correlations[1] + correlations[2]) / 4
    return {"tagged_current_probability": round(accept, 12), "matched_reference_fidelity": round(fidelity, 12),
            "same_quadrature_probabilities_pp_pm_mp_mm": laws}


def run():
    stock, frame, turns, marked_turns, booking = booked_arms()
    a, b, host = frame.T
    offers = {"original": stock, "host_blank": host, "upper": (a + 1j*b)/np.sqrt(2),
              "lower": (a - 1j*b)/np.sqrt(2)}
    counters = {key: ordinary(offer, host, turns, marked_turns) for key, offer in offers.items()}
    np.testing.assert_allclose(counters["upper"][0], counters["lower"][0], atol=TOL, rtol=0)
    np.testing.assert_allclose(counters["upper"][1], counters["lower"][1], atol=TOL, rtol=0)
    assert abs(counters["original"][1] - counters["host_blank"][1]) > TOL

    forward, blank = None, None
    for U in turns:
        for V in marked_turns:
            joint, weights = retained(frame, U, V, "phase")
            sample = read_joint(joint)
            np.testing.assert_allclose(weights, [.0625] * 4, atol=TOL, rtol=0)
            assert sample["matched_reference_fidelity"] == 1
            control, _ = retained(frame, U, V, "blank")
            forward, blank = sample, read_joint(control)
            assert blank["tagged_current_probability"] == 0
    assert forward is not None and blank is not None
    dephased = read_joint(np.diag(np.diag(joint)))
    assert dephased["matched_reference_fidelity"] == .5
    return {"booking": booking, "archive_topology_sha256": sha256(routes.CENSUS.read_bytes()).hexdigest(),
            "ordinary_fresh_bookings": {
                key: {"first_minus_count_probabilities_0_through_8": np.round(counts, 12).tolist(),
                      "receiver_intensity_click_probability_after_partner_contact": round(p, 12),
                      "signed_sector_exchange_probability": 0}
                for key, (counts, p) in counters.items()},
            "ordinary_original_vs_blank_first_count_total_variation": round(
                float(np.abs(counters["original"][0] - counters["host_blank"][0]).sum() / 2), 12),
            "retained_count_pairs_checked": len(turns)*len(marked_turns),
            "retained_reference": forward, "retained_dephased_reference": dephased, "retained_host_blank": blank}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_text()):
        raise SystemExit("Neutral phase-current receipt differs from the saved replay")
    print("Checked both native bookings, four fresh launches and 81 retained setting pairs.")
