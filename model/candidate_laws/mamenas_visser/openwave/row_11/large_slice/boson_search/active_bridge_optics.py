"""Read transverse polarization controls across the strongest enrolled clear active link."""

import argparse
from hashlib import sha256
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.lean_10m_evidence import colour_identity_readout as colour
from ....row_29.emitted_plane.measure import chord_in_receiver_frame

HERE = Path(__file__).resolve().parent
RESULT = HERE / "active-bridge-optical-polarization.json"
LABELS = ("H", "V", "D", "A", "R", "L")
SHOTS = 512
SEEDS = (353041, 353053)


def nomination():
    selection = json.loads(colour.RESULT.read_bytes())["rebooked_source_sensitivity"]
    fingerprint = sha256(json.dumps(selection, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    return selection["largest_first_window_clear_link"], fingerprint


def enroll(topology, files):
    addresses, words, rows, nominees, (slots, ports, peer_ports), clicks, provenance = colour.cohort(topology, files)
    selected, fingerprint = nomination()
    target, receiver = selected["donor_row_port"], selected["receiver_row_port"]
    (index,) = np.flatnonzero((rows[::2] == receiver[0]) & (rows[1::2] == target[0]))
    pair = [2 * index, 2 * index + 1]
    assert int(ports[index]) == receiver[1] and int(peer_ports[index]) == target[1] and nominees[pair[1]]
    return {
        "low_and_high_rows": rows[pair].tolist(),
        "low_and_high_ports": [receiver[1], target[1]], "lower_gateway_slot": int(slots[index]),
        "owner_addresses": [str(addresses[i]) for i in pair], "sector_words": words[pair].tolist(),
        "original_reader_words": {str(t): data[rows[pair]].tolist() for t, data in clicks.items()},
        "source_nomination_section_sha256": fingerprint, **provenance,
    }


def weights(q, n):
    return np.stack([comb(n, k) * q**k * (1 - q)**(n - k) for k in range(n + 1)], axis=-1)


def prepared_reference_readout(gateway, launch):
    """Use transverse H, D and circular receiver stocks on the same physical gateway."""
    trials = 2**18
    seeds = (881711, 881719)
    stations = [np.random.default_rng(seed) for seed in seeds]
    margin = sqrt(log(96/.01)/(2*trials))
    references = {}
    slopes = []
    for name in ("H", "D", "R", "L"):
        peer = launch[LABELS.index(name)]
        q = np.clip((1 - abs(launch @ peer.conj())**2) / 2, 0, 1)
        rates = np.clip(1 - abs((gateway @ peer)[:, 0])**2, 0, 1)
        predicted = weights(q, 8) @ rates
        counted = []
        for station in stations:
            # Each histogram represents all trials; use the actual terminal
            # probability conditional on each of the nine possible bank counts.
            banks = np.array([station.multinomial(trials, weights(x, 8)) for x in q])
            counted.append(station.binomial(banks, rates).sum(axis=1).tolist())
        assert np.max(abs(np.asarray(counted) / trials - predicted)) <= margin
        references[name] = {
            "terminal_probabilities_launch_order_H_V_D_A_R_L": np.round(predicted, 9).tolist(),
            "fresh_terminal_counts_by_station": counted,
        }
        # The four reference Stokes vectors are +Q,+U,+V,-V, respectively.
        vector = {"H": (1, 0, 0), "D": (0, 1, 0), "R": (0, 0, 1), "L": (0, 0, -1)}[name]
        slopes.append(-np.array(vector) * (8 * weights(0.25, 7) @ np.diff(rates)) / 4)
    rank = np.linalg.matrix_rank(slopes)
    assert rank == 3
    right_rates = references["R"]["terminal_probabilities_launch_order_H_V_D_A_R_L"]
    left_rates = references["L"]["terminal_probabilities_launch_order_H_V_D_A_R_L"]
    assert right_rates[4] == left_rates[5] and right_rates[5] == left_rates[4]
    assert right_rates[4] - right_rates[5] > .14
    return {
        "scope": "Fresh source AND receiving preparations on the existing clear gateway. The archived launch and receiving references are real.",
        "launch_order": list(LABELS), "trials_per_setting_per_station": trials,
        "fresh_station_seeds": list(seeds), "prepared_terminal_response_rank_at_unpolarized_input": int(rank),
        "simultaneous_99_margin_on_48_terminal_probabilities": round(margin, 9),
        "receiving_references": references,
    }


def run(target):
    selected, fingerprint = nomination()
    assert fingerprint == target["source_nomination_section_sha256"]
    assert selected["donor_row_port"] == [target["low_and_high_rows"][1], target["low_and_high_ports"][1]]
    assert selected["receiver_row_port"] == [target["low_and_high_rows"][0], target["low_and_high_ports"][0]]
    addresses = tuple(map(int, target["owner_addresses"]))
    ports = tuple(target["low_and_high_ports"])
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), target["sector_words"])
    sectors = (np.array(target["sector_words"])[:, None] >> np.arange(12)) & 1
    assert sectors[0, ports[0]] == sectors[1, ports[1]] == 0
    axis = chord_in_receiver_frame(addresses[1], addresses[0])[:3]
    h = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    h /= np.linalg.norm(h)
    v = np.cross(axis, h)
    launch = np.array([h, v, (h+v)/sqrt(2), (h-v)/sqrt(2), (h+1j*v)/sqrt(2), (h-1j*v)/sqrt(2)])
    np.testing.assert_allclose(launch @ axis, 0, atol=1e-14)
    internal = np.array([colour.rotation_bank(*edge) for edge in law.LABELLING])
    gateway = colour.rotation_bank(*ports)[:, 0]
    departed_norms = np.sum(abs(gateway @ launch.T)**2, axis=1)
    np.testing.assert_allclose(departed_norms, 1, atol=1e-13)
    rays = np.zeros((2, 12, 3))
    rays[:, :, 0] = 1
    native_draw = sim.wide_draws(202)
    rates, tangent, receiver_counts = [], [], []
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    for t in range(1000):
        for seam in range(30) if t % 2 == 0 else reversed(range(30)):
            a, b = law.LABELLING[seam]
            overlap = np.einsum("ij,ij->i", rays[:, a], rays[:, b]) * (sectors[:, a] == sectors[:, b])
            offered = native_draw(t, sim.INTERNAL, seam, addresses, 8)
            count = (offered < np.clip((1-overlap**2)/2, 0, 1)[:, None]).sum(axis=1)
            for port in (a, b):
                rays[:, port] = (internal[seam, count, sectors[:, port]] @ rays[:, port, :, None])[:, :, 0]
        peer = rays[0, ports[0]].copy()
        donor = rays[1, ports[1]].copy()
        conditional = 1 - (gateway @ peer)[:, 0]**2
        np.testing.assert_allclose(departed_norms * conditional[:, None],
                                   np.broadcast_to(conditional[:, None], (9, 6)), atol=2e-13)
        q = np.clip((1 - abs(launch @ peer)**2) / 2, 0, 1)
        np.testing.assert_array_equal(q[4], q[5])
        marginals = weights(q, 8) @ conditional
        rates.append(marginals)
        # Local response to the normalized transverse linear Stokes coordinates
        # around Q=U=V=0, after summing the eight signed comparisons at this date.
        a, b = h @ peer, v @ peer
        derivative = 8 * weights(q[4], 7) @ np.diff(conditional)
        tangent.append(-derivative * np.array([a*a-b*b, 2*a*b, 0.]) / 4)
        fresh = []
        for rng in rngs:
            n = rng.binomial(8, q[:, None], size=(6, SHOTS))
            fresh.append((rng.random(n.shape) < conditional[n]).sum(axis=1))
        receiver_counts.append(fresh)
        offers = native_draw(t, sim.EXTERNAL, target["lower_gateway_slot"], (addresses[0],), 8)[0]
        k = np.count_nonzero(offers < np.clip((1-(peer @ donor)**2)/2, 0, 1))
        rays[0, ports[0]] = gateway[k] @ peer
        rays[1, ports[1]] = gateway[k] @ donor
        if str(t+1) in target["original_reader_words"]:
            u = native_draw(t, sim.READER, 0, addresses, 24).reshape(2, 2, 12)
            detected = (u < (1-rays[:, None, :, 0]**2)) @ (1 << np.arange(12))
            np.testing.assert_array_equal(detected, target["original_reader_words"][str(t+1)])

    segments = []
    for start, stop in ((0, 500), (500, 1000)):
        matrix = np.asarray(tangent[start:stop])
        singular = np.linalg.svd(matrix / sqrt(stop-start), compute_uv=False)
        assert singular[1] > 0 and singular[2] == 0.
        readings = np.asarray(rates[start:stop])
        fresh = np.array(receiver_counts[start:stop])
        outcomes = {}
        for x, y in ((0, 1), (2, 3), (4, 5)):
            gap = readings[:, x]-readings[:, y]
            weights_by_date = np.where(gap >= 0, 1, -1)
            fresh_contrast = (weights_by_date[:, None] * (fresh[:, :, x]-fresh[:, :, y])).mean(axis=0)/SHOTS
            outcomes[LABELS[x]+"/"+LABELS[y]] = {
                "mean_absolute_native_terminal_probability_gap": round(float(abs(gap).mean()), 9),
                "terminal_gap_same_fixed_comparison_bank": 0,
                "fresh_station_signed_probability_contrasts": np.round(fresh_contrast, 9).tolist(),
                "fresh_unweighted_terminal_clicks_by_station_and_launch": fresh[:, :, (x,y)].sum(axis=0).tolist(),
            }
        np.testing.assert_array_equal(readings[:, 4], readings[:, 5])
        segments.append({"sweeps": [start+1, stop], "opposed_launches": outcomes,
                         "rms_singular_values_terminal_stokes_jacobian": np.round(singular, 9).tolist()})
    return {
        "target": target, "physical_chart_h_v_chord": np.round([h,v,axis], 12).tolist(),
        "interpreted_mode": "single-booking controlled transverse launch at the active gateway after the original internal sweep",
        "original_terminal_bits_verified": 96, "independent_fresh_station_seeds": list(SEEDS),
        "fresh_trials_per_station_per_launch_per_booking": SHOTS,
        "exact_helicity_sign_and_terminal_probability_gap_all_1000_bookings": 0,
        "simultaneous_99_fresh_probability_contrast_margin": round(sqrt(log(24/.01)/(500*SHOTS)), 9),
        "windows": segments, "prepared_references": prepared_reference_readout(gateway, launch),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topology", type=Path)
    parser.add_argument("--files", type=Path, nargs=3, metavar=("WORDS","SWEEP1","SWEEP1000"))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if bool(args.files) != bool(args.topology) or (args.write and not args.files):
        parser.error("Full enrollment needs --topology and --files. Writing a receipt requires full enrollment.")
    target = enroll(args.topology, args.files) if args.files else json.loads(RESULT.read_text())["target"]
    record = run(target)
    if args.write:
        RESULT.write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")
    elif record != json.loads(RESULT.read_text()):
        raise SystemExit("Active-bridge detector replay differs from its receipt.")
    print(json.dumps(record["windows"], indent=2))
