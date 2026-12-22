"""Measure a one-contact perturbation on the active optical gateway and its recorded neighbors."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "active-propagation-source.json"
RESULT = HERE / "active-propagation-lags.json"
IMPULSES = tuple(range(500, 985, 16))
LAGS = 9


def run():
    data = json.loads(SOURCE.read_bytes())
    rows = np.array([o["row"] for o in data["owners"]])
    addresses = tuple(int(o["address"]) for o in data["owners"])
    words = np.array([o["sector_word"] for o in data["owners"]])
    tags = (words[:, None] >> np.arange(12)) & 1
    lo, hi = data["row_span"]
    octets = {}
    for key, record in data["retrieved"].items():
        payload = bytes.fromhex(record["hex"])
        assert (
            sha256(payload).hexdigest() == record["sha256"]
            and len(payload) == record["byte_count"]
        )
        octets[key] = payload
    assert [
        int.from_bytes(octets["owners"][52 * (r - lo) : 52 * (r - lo + 1)], "big")
        for r in rows
    ] == list(addresses)
    np.testing.assert_array_equal(
        words, np.frombuffer(octets["words"], "<u2")[rows - lo]
    )
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), words)
    instant = {int(k.split("-")[1]) for k in octets if k.startswith("signs-")}
    internal = np.array([rotation_bank(*e) for e in law.LABELLING])
    links = [
        tuple(e)
        for e in data["reciprocal_links_low_high_slot_back_port_backport_active"]
    ]
    gateways = np.array([rotation_bank(e[4], e[5]) for e in links])
    for i, e in enumerate(links):
        if not e[-1]:
            np.testing.assert_allclose(
                gateways[i], np.broadcast_to(np.eye(3), gateways[i].shape), atol=1e-14
            )
    for _, _, p, q in data["exterior_antipodal_ports"]:
        exterior = rotation_bank(p, q)
        np.testing.assert_allclose(
            exterior, np.broadcast_to(np.eye(3), exterior.shape), atol=1e-14
        )
    (donor,) = np.flatnonzero(rows == 9322124)
    (peer,) = np.flatnonzero(rows == 9322116)
    (active,) = [i for i, e in enumerate(links) if len({donor, peer} & set(e[:2])) == 2]
    assert links[active][-1]
    leaves = np.array([i for i, o in enumerate(data["owners"]) if o["role"] == "leaf"])
    remote = np.array([i for i in range(len(rows)) if i not in (donor, peer)])
    boundary = [i for i, e in enumerate(links) if len({donor, peer} & set(e[:2])) == 1]
    assert len(boundary) == 4 and all(not links[i][-1] for i in boundary)
    exits = []
    for i in boundary:
        a, b, _, _, p, q, _ = links[i]
        exits.append([int(tags[a, p]), int(tags[b, q])])
        assert tags[a, p] != tags[b, q] or (tags[a, p] == 1 and tags[b, q] == 1)
    assert all(sum(leaf in links[i][:2] for i in boundary) == 1 for leaf in leaves)
    clock_ports = np.array([o["internal_clock_port"] for o in data["owners"]])
    full_reference = np.sqrt((np.arange(5) / 2) * (4 + np.arange(5) / 2) / 12)
    clock_nodes = [np.flatnonzero(np.isin(clock_ports, edge)) for edge in law.LABELLING]
    # Every impulse occurs on an odd numbered sweep (forward internal order).
    parked = max(i for i, e in enumerate(law.LABELLING) if 10 in e)
    draw = sim.wide_draws(202)
    rows_bits = 1 << np.arange(12)

    def service(rays, t, off, local_uniforms, edge_uniforms, reader_uniforms):
        banks = np.zeros((len(rows), 33), np.uint8)
        delta_clock = np.zeros(len(rows))
        for j in range(30) if t % 2 == 0 else reversed(range(30)):
            a, b = law.LABELLING[j]
            overlap = np.einsum("ij,ij->i", rays[:, a], rays[:, b]) * (
                tags[:, a] == tags[:, b]
            )
            masks = local_uniforms[j] < np.clip((1 - overlap**2) / 2, 0, 1)[:, None]
            counts = masks.sum(axis=1)
            banks[:, j] = np.packbits(masks, axis=1, bitorder="little").ravel()
            enrolled = clock_nodes[j]
            delta_clock[enrolled] += full_reference[np.minimum(counts[enrolled], 4)]
            for port in (a, b):
                past = rays[:, port].copy()
                rays[:, port] = (internal[j, counts, tags[:, port]] @ past[:, :, None])[
                    :, :, 0
                ]
                if off and j == parked and port == 10:
                    rays[donor, port] = past[donor]
        edge_masks = []
        for i, (a, b, slot, back, p, q, live) in enumerate(links):
            v = float(rays[a, p] @ rays[b, q]) if tags[a, p] == tags[b, q] else 0.0
            mask = edge_uniforms[i] < np.clip((1 - v * v) / 2, 0, 1)
            count = int(mask.sum())
            bank = np.packbits(mask, bitorder="little")[0]
            edge_masks.append(bank)
            banks[a, 30 + slot] = bank
            banks[b, 30 + back] = bank
            if live:
                rays[a, p] = gateways[i, count, tags[a, p]] @ rays[a, p]
                rays[b, q] = gateways[i, count, tags[b, q]] @ rays[b, q]
        probs = 1 - rays[:, :, 0] ** 2
        detected = reader_uniforms < probs[:, None, :]
        return banks, np.array(edge_masks), probs, detected, delta_clock

    rays = np.zeros((len(rows), 12, 3))
    rays[:, :, 0] = 1
    visits = np.zeros(len(rows))
    trials = []
    verified_signs = verified_clicks = 0
    for t in range(1000):
        local = [draw(t, sim.INTERNAL, j, addresses, 8) for j in range(30)]
        edge = [draw(t, sim.EXTERNAL, e[2], (addresses[e[0]],), 8)[0] for e in links]
        reader = draw(t, sim.READER, 0, addresses, 24).reshape(len(rows), 2, 12)
        if t in IMPULSES:
            changed = rays.copy()
            first = t
            clock0 = visits.copy()
            traces = []
        banks, shared, prob, obs, elapsed = service(rays, t, False, local, edge, reader)
        visits += elapsed
        if t + 1 in instant:
            kept = np.frombuffer(octets[f"signs-{t + 1}"], "u1").reshape(
                hi - lo + 1, 33
            )[rows - lo]
            orig = np.frombuffer(octets[f"clicks-{t + 1}"], "<u2").reshape(
                hi - lo + 1, 2
            )[rows - lo]
            np.testing.assert_array_equal(banks[:, :30], kept[:, :30])
            for a, b, slot, back, *_ in links:
                assert banks[a, 30 + slot] == kept[a, 30 + slot] == kept[b, 30 + back]
            np.testing.assert_array_equal(obs @ rows_bits, orig)
            verified_signs += (30 * len(rows) + len(links)) * 8
            verified_clicks += obs.size
        if t >= IMPULSES[0] and t - first < LAGS:
            _, altered, alternate, clicks, _ = service(
                changed, t, t == first, local, edge, reader
            )
            np.testing.assert_array_equal(alternate[remote], prob[remote])
            np.testing.assert_array_equal(clicks[remote], obs[remote])
            altered_bits = np.array([int(b).bit_count() for b in altered ^ shared])
            changed_prob = np.max(abs(alternate - prob), axis=1)
            traces.append(
                {
                    "lag": t - first,
                    "receiver_baseline_clock_elapsed": round(
                        float(visits[peer] - clock0[peer]), 9
                    ),
                    "donor_max_terminal_probability_change": round(
                        float(changed_prob[donor]), 9
                    ),
                    "receiver_max_terminal_probability_change": round(
                        float(changed_prob[peer]), 9
                    ),
                    "receiver_active_port_probability_change": round(
                        float(alternate[peer, 8] - prob[peer, 8]), 9
                    ),
                    "active_shared_bits_changed": int(altered_bits[active]),
                    "exterior_shared_bits_changed": altered_bits[boundary].tolist(),
                    "receiver_terminal_bits_changed": int(
                        (clicks[peer] != obs[peer]).sum()
                    ),
                }
            )
            if t - first == LAGS - 1:
                trials.append({"impulse_sweep": first + 1, "lags": traces})
    keys = (
        "receiver_max_terminal_probability_change",
        "receiver_terminal_bits_changed",
        "active_shared_bits_changed",
    )
    headlines = [
        {k: sum(c["lags"][lag][k] > 1e-9 for c in trials) for k in keys}
        | {
            "lag": lag,
            "trials_with_exterior_shared_sign_difference": sum(
                sum(c["lags"][lag]["exterior_shared_bits_changed"]) > 0 for c in trials
            ),
        }
        for lag in range(LAGS)
    ]
    boundary_witness = trials[0]["lags"][3]
    witness = abs(boundary_witness["receiver_active_port_probability_change"]) / 3
    assert witness > 0.02899
    paired_exterior_sign_changes = sum(
        sum(item["exterior_shared_bits_changed"])
        for trial in trials
        for item in trial["lags"]
    )
    assert paired_exterior_sign_changes == 0
    return {
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "archive_sweeps_verified": sorted(instant),
        "distinct_original_signed_draws_verified": verified_signs,
        "original_terminal_bits_verified": verified_clicks,
        "impulses": len(trials),
        "donor": int(rows[donor]),
        "receiver": int(rows[peer]),
        "parked_internal_native_seam": list(law.LABELLING[parked]),
        "parked_endpoint_port": 10,
        "receiver_internal_clock_port": int(clock_ports[peer]),
        "exterior_reciprocal_rows_in_report_order": [
            [int(rows[e[0]]), int(rows[e[1]])] for e in (links[i] for i in boundary)
        ],
        "exterior_sector_pairs_in_report_order": exits,
        "paired_counterfactual_exterior_sign_bits": len(trials)
        * LAGS
        * len(boundary)
        * 8,
        "paired_counterfactual_exterior_sign_changes": paired_exterior_sign_changes,
        "local_wave_boundary_witness": {
            "receiver_rows": [9322118, 9322137],
            "native_impulse_sweep": 501,
            "witness_sweep": 504,
            "field": "Probability difference at each owner's unique active port terminal reader",
            "foreign_witness_centered_temporal_change": 0,
            "foreign_witness_mass_term": 0,
            "normalized_three_neighbor_laplacian_absolute": round(witness, 9),
        },
        "four_exterior_reader_rows": rows[leaves].tolist(),
        "all_exterior_terminal_probability_changes": 0,
        "route_evidence": "One active adjacent material receiver. All four exits from the two-owner component have identity turns for every comparison outcome. Shared signs on those exits are separately tested.",
        "lags_with_any_difference_across_31_starts": headlines,
        "individual_paired_interventions": trials,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = run()
    if args.write:
        RESULT.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_text()) != record:
        raise SystemExit("Lag replay mismatch")
    print(
        record["distinct_original_signed_draws_verified"],
        record["original_terminal_bits_verified"],
    )
    print(record["lags_with_any_difference_across_31_starts"])
