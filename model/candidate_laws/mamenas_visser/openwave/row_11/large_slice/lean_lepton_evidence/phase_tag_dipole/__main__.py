"""Attach the phase-tagged 10M charge exchange to its finite Coulomb dipole."""

import argparse
from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from model.executable_model import cell
from .....row_20.comparison_green.instrument import lean_labels
from ..neutral_current import archive, law, reciprocal, recorded_owners
from ..retained_host_rejection.__main__ import RECEIPT as SOURCE, enroll, laws


RECEIPT = Path(__file__).with_name("receipt.json")
AGES = 512
SHOTS = 2**34
ALPHA_SHARE = .01 / 4096
SEEDS = (973309, 973313)
TOL = 2e-12
TERMINAL_CAP = 1e-9


def radius(n):
    return np.sqrt(log(2 / ALPHA_SHARE)/(2*n)) + TOL


def dark(occupancy):
    return 1/3 + occupancy/6


def sign_calibration():
    """Independently average the three normalized reference probe outputs."""
    probes = np.eye(6)[:3]
    frequencies = [(1 - abs(probes @ v.conj())**2).mean()/2 for v in np.eye(6)]
    np.testing.assert_allclose(frequencies, [dark(0)]*3 + [dark(1)]*3, rtol=0, atol=TOL)
    # Check the corresponding averaged effects on the full two-sector stock.
    effect = (np.eye(6) - probes.T @ probes/3)/2
    np.testing.assert_allclose(effect, np.eye(6)*dark(0) + law.SECTORS[1]/6, rtol=0, atol=TOL)


def profiles(word, before, after):
    board = cell()
    lap = board.laplacian().toarray()
    bookings_per_visit = 2*len(board.seams)
    scale = AGES / bookings_per_visit
    initial = np.stack((word, word - np.eye(12)[before] + np.eye(12)[after]))
    assert set(initial.ravel()) == {0, 1}
    pulse = initial[1] - initial[0]
    step = np.eye(12) - lap / bookings_per_visit
    visit = np.linalg.matrix_power(step, AGES)
    total = np.zeros_like(initial)
    stocks = initial.copy()
    for _ in range(AGES):
        total += stocks
        stocks = stocks @ step
    average = total / AGES
    telescope = scale * (average[1] - average[0])
    remainder = visit @ pulse
    assert np.max(abs(remainder)) <= TERMINAL_CAP
    np.testing.assert_allclose(lap @ telescope, pulse - remainder, rtol=0, atol=TOL)
    green = np.linalg.pinv(lap)
    stationary = green @ pulse
    np.testing.assert_allclose(telescope + green @ remainder, stationary, rtol=0, atol=TOL)
    return initial, average, lap, scale, stationary, remainder, pulse


def count_group(phase, word, old, new, labs):
    initial, average, lap, scale, green, remainder, pulse = profiles(word, old, new)
    remote = [site for site in range(12) if site not in (old, new)]
    remote_witness = max(remote, key=lambda site: abs(green[site]))
    assert abs(green[remote_witness]) > .01
    banks = []
    for rng in labs:
        standards = rng.binomial(SHOTS, [dark(0), dark(1)])
        gain = (standards[1] - standards[0]) / SHOTS
        gain_error = 2*radius(SHOTS)
        assert gain > gain_error
        panels = {}
        for name, (reference, moved) in (("retained", average), ("ordinary", initial)):
            blank = rng.binomial(SHOTS, dark(reference))
            frequencies = dark(moved)
            outcomes = np.stack([phase[:, :2]*p for p in frequencies],
                                axis=0).reshape(12, -1)
            lit = np.broadcast_to(phase[:, :2].ravel(), outcomes.shape) - outcomes
            refused = np.broadcast_to(phase[:, 2:].ravel(), outcomes.shape)
            probabilities = np.column_stack((outcomes, lit, refused))
            np.testing.assert_allclose(probabilities.sum(axis=1), 1, atol=TOL, rtol=0)
            weights = np.rint(probabilities*10**13).astype(np.int64)
            weights[:, -1] += 10**13 - weights.sum(axis=1)
            sampling = weights/10**13
            np.testing.assert_allclose(sampling, probabilities, atol=TOL, rtol=0)
            counts = rng.multinomial(SHOTS, sampling)
            dark_counts = counts[:, :8].reshape(12, 4, 2).sum(axis=1)
            accepted = dark_counts + counts[:, 8:16].reshape(12, 4, 2).sum(axis=1)
            assert np.all(accepted > 0)
            diff = dark_counts / accepted - blank[:, None] / SHOTS
            delta_error = radius(accepted) + radius(SHOTS)
            decoded = scale * diff / gain
            uncertainty = scale * (delta_error + abs(diff)*gain_error/gain) / (gain - gain_error)
            forecast = scale * (moved - reference)
            assert np.all(abs(decoded - forecast[:, None]) <= uncertainty)
            charge = lap @ decoded + remainder[:, None]
            charge_error = abs(lap) @ uncertainty
            if name == "retained":
                assert np.all(abs(charge - pulse[:, None]) <= charge_error)
                assert np.all(charge[new] - charge_error[new] > .9)
                assert np.all(charge[old] + charge_error[old] < -.9)
                assert np.all(abs(decoded[remote_witness]) - uncertainty[remote_witness] > .01)
            else:
                assert np.all(abs(decoded[remote_witness]) <= uncertainty[remote_witness])
            panels[name] = {
                "unshifted_reference_dark_counts_by_port": blank.tolist(),
                "joint_dark_bright_untagged_no_transfer_by_sign_then_phase": counts.tolist(),
                "potential_by_port_then_phase": np.round(decoded, 12).tolist(),
                "potential_radius": np.round(uncertainty, 12).tolist(),
            }
            if name == "retained":
                panels[name]["source_load_by_port_then_phase"] = np.round(charge, 12).tolist()
                panels[name]["source_load_radius"] = np.round(charge_error, 12).tolist()
        banks.append({"clear_and_marked_standard_dark": standards.tolist(), "instruments": panels})
    return {"partner_and_receiver_ports": [old, new], "tag_rate_per_start_by_phase": np.round(phase[:, :2].sum(axis=0), 12).tolist(),
            "original_mark_word": word.tolist(), "exact_green_potential": np.round(green, 12).tolist(),
            "remote_witness_port": remote_witness, "maximum_terminal_excess_bound": TERMINAL_CAP,
            "banks": banks}


def run():
    sign_calibration()
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    prior = json.loads(SOURCE.read_bytes())
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    results = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, dest, _ = reciprocal(center, slot, peers)
        coordinates, booking = enroll(center, slot, peers)
        saved, = (link for link in prior["links"] if link["peer_row"] == peer["reported_row"])
        assert all(booking[k] == saved[k] for k in booking)
        words = (peer["sector_word"] >> np.arange(12)) & 1
        dates = np.asarray(booking["receiver_local_pass_numbers"])
        seams = [edge for edge in law.LABELLING if dest in edge]
        for parity, seam in enumerate((seams[0], seams[-1])):
            selected = dates % 2 == parity
            if not np.any(selected):
                continue
            old, = (site for site in seam if site != dest)
            phase = laws(coordinates[selected], "retained_both").mean(axis=0)
            group = count_group(phase, words, old, dest, labs)
            results.append({"peer_row": peer["reported_row"], "appointments": int(selected.sum()), **group})
    assert sum(result["appointments"] for result in results) == 1498
    return {"host_rejection_receipt_sha256": sha256(SOURCE.read_bytes()).hexdigest(), "ages": AGES,
            "starts_per_setting": SHOTS, "bank_seeds": list(SEEDS),
            "native_to_finite_green_ports": lean_labels(cell()), "groups": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise SystemExit("Phase-tag dipole receipt differs from the replay")
    print("Verified the same-event phase tags and both finite source dipoles.")
