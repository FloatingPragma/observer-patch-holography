"""Join the actual marked partner clock with the clear phase and charge readings."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..neutral_current import archive, booked_words, law, reciprocal, recorded_owners, sim
from ..neutral_partner_return import axes
from ..phase_tag_dipole.__main__ import RECEIPT as DIPOLE
from ..retained_host_rejection.__main__ import enroll, laws


REPORT = Path(__file__).with_name("receipt.json")
SHOTS = 2**19
SEEDS = (978847, 978853)
TOL = 2e-12
LOG_BUDGET = log(2 * 64/.01)


def offered_partner(peer, dest, dates):
    """Use the same local words as terminal validation, stopping at the named offer."""
    bank = booked_words(peer)
    sector = (peer["sector_word"] >> np.arange(12)) & 1
    stocks = np.repeat([[1., 0., 0.]], 12, axis=0)
    reading = []
    for date, posts in enumerate(bank):
        seams = range(30) if date % 2 == 0 else range(29, -1, -1)
        first = next(i for i in seams if dest in law.LABELLING[i])
        for index in (*seams, 30, 31, 32):
            if index < 30:
                edge = ports = law.LABELLING[index]
            else:
                port, edge = peer["gateways"][index - 30]
                ports = (port,)
            turn = sim.rotation(*edge, int(posts[index]).bit_count()).real
            if index == first and date in dates:
                partner, = (port for port in ports if port != dest)
                assert sector[partner] and not sector[dest]
                reference_turn = sim.rotation(*edge, sim.SHOTS)[3:, 3:]
                circles, phases, pole = axes(reference_turn)
                compass = np.column_stack((pole, circles))
                probabilities = abs(compass.conj().T @ stocks[partner])**2
                carried = turn[3:, 3:]
                output = abs((carried @ compass).conj().T @ (carried @ stocks[partner]))**2
                np.testing.assert_allclose(output, probabilities, atol=TOL, rtol=0)
                np.testing.assert_allclose(output[1], output[2], atol=TOL, rtol=0)
                reading.append((partner, phases[0], output))
            for port in ports:
                offset = sector[port] * 3
                stocks[port] = turn[offset:offset + 3, offset:offset + 3] @ stocks[port]
    assert len(reading) == len(dates)
    return reading


def draw(rng, probabilities):
    # Round replay frequencies before seeding the recorded comparison.
    weights = np.rint(probabilities * 10**13).astype(np.int64)
    rows = np.arange(len(weights))
    largest = weights.argmax(axis=1)
    weights[rows, largest] += 10**13 - weights.sum(axis=1)
    sampling = weights / 10**13
    np.testing.assert_allclose(sampling, probabilities, atol=TOL, rtol=0)
    return rng.multinomial(SHOTS, sampling)


def compare(neutral, lines, gap, labs):
    tags = neutral[:, :, :2]
    weights = tags.sum(axis=1)
    weights /= weights.sum(axis=0)
    line_reference = weights.T @ lines
    exact = (line_reference[0] - line_reference[1])[0]
    observations = []
    for rng in labs:
        ramsey = rng.binomial(SHOTS, (1 + np.array([np.cos(gap), np.sin(gap)]))/2)
        cosine, sine = 2*ramsey/SHOTS - 1
        measured_gap = float(np.arctan2(sine, cosine))
        gap_radius = float(np.arcsin(2 * sqrt(LOG_BUDGET/SHOTS)))
        assert abs(measured_gap - gap) <= gap_radius
        reference = draw(rng, lines)
        forecast = weights.T @ (reference / SHOTS)
        forecast_radius = sqrt(LOG_BUDGET / (2*SHOTS)) * np.linalg.norm(weights, axis=0) + TOL
        assert np.all(abs(forecast - line_reference) <= forecast_radius[:, None])
        tagged = tags[:, :, :, None] * lines[:, None, None, :]
        control = np.array([[1, 0, 0], [0, 1, 1]])
        panels = {}
        for name, allow in (("retained", np.ones((2, 3))), ("supplied_match", control)):
            admitted = tagged * allow
            rejected = tagged * (1 - allow)
            full = np.column_stack((admitted.reshape(-1, 24), rejected.reshape(-1, 24),
                                    neutral[:, :, 2:].reshape(-1, 8)))
            sample = draw(rng, full)
            total = sample.sum(axis=0)
            measured = total[:24].reshape(4, 2, 3).sum(axis=0)
            accepted = measured.sum(axis=1)
            fraction = measured[:, 0] / accepted
            pooled_diff = fraction[0] - fraction[1]
            eps = sqrt(LOG_BUDGET / (2*len(tags)*SHOTS)) + TOL
            q = accepted / (len(tags)*SHOTS)
            conditional_radius = (1 + fraction)*eps / (q - eps)
            if name == "retained":
                assert np.all(abs(fraction - forecast[:, 0]) <= conditional_radius + forecast_radius)
                assert abs(pooled_diff) > conditional_radius.sum()
            else:
                np.testing.assert_array_equal(fraction, [1., 0.])
            panels[name] = {"accepted_axial_fraction_by_phase": np.round(fraction, 12).tolist(),
                            "conditional_radius": np.round(conditional_radius, 12).tolist(),
                            "pooled_axial_difference": round(float(pooled_diff), 12),
                            "counts_by_accept_reject_and_no_tag": total.tolist()}
        observations.append({"independent_ramsey_bright_counts": ramsey.tolist(),
                             "measured_gap_rad": round(measured_gap, 12), "gap_radius_rad": round(gap_radius, 12),
                             "independent_clock_counts_sha256": sha256(reference.astype("<i8").tobytes()).hexdigest(),
                             "forecast_axial_by_phase": np.round(forecast[:, 0], 12).tolist(),
                             "forecast_radius": np.round(forecast_radius, 12).tolist(), "panels": panels})
    return {"expected_pooled_axial_difference": round(float(exact), 12), "labs": observations}


def run():
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    previous = json.loads(DIPOLE.read_bytes())
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    result = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, dest, _ = reciprocal(center, slot, peers)
        stock, booking = enroll(center, slot, peers)
        offers = offered_partner(peer, dest, set(booking["receiver_local_pass_numbers"]))
        address, phase, lines = zip(*offers, strict=True)
        neutral = laws(stock, "retained_both")
        for partner in sorted(set(address)):
            selected = np.asarray(address) == partner
            old, = (g for g in previous["groups"] if g["peer_row"] == peer["reported_row"]
                    and g["partner_and_receiver_ports"] == [partner, dest])
            assert old["appointments"] == selected.sum()
            grouped = neutral[selected]
            np.testing.assert_allclose(grouped[:, :, :2].sum(axis=1).mean(axis=0),
                                       old["tag_rate_per_start_by_phase"], atol=TOL, rtol=0)
            gap = phase[selected.argmax()]
            np.testing.assert_allclose(np.asarray(phase)[selected], gap, atol=TOL, rtol=0)
            result.append({"peer_row": peer["reported_row"], "marked_and_receiving_ports": [partner, dest],
                           "appointments": int(selected.sum()), "marked_reference_gap_rad": round(gap, 12),
                           **compare(grouped, np.asarray(lines)[selected], gap, labs)})
    assert sum(item["appointments"] for item in result) == 1498
    return {"dipole_receipt_sha256": sha256(DIPOLE.read_bytes()).hexdigest(), "starts_per_date": SHOTS,
            "seeds": list(SEEDS), "transfers": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        REPORT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(REPORT.read_bytes()):
        raise SystemExit("Marked partner clock receipt differs from the replay")
    print("Verified booked marked references, joint neutral tags, and matched-charge controls.")
