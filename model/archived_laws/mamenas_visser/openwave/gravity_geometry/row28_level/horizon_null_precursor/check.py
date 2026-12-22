"""Compare inward gateway records with the material read at the LSS202 center."""

import argparse
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from ..horizon_diamond_transport import replay as transport


RECEIPT = Path(__file__).with_name("result.json")
PROBE_CUTS = (130, 133, 135, 140)


def direct_records(replay, waiting, center, gate, sweep):
    sender = gate.other(center)
    p, q = gate.port_at(center), gate.port_at(sender)
    center_ray = waiting[sweep - 1, replay.index[center], p]
    sender_ray = waiting[sweep - 1, replay.index[sender], q]
    aligned = center_ray
    crossed = transport.orthogonal(center_ray)
    phase_blind = transport.orthogonal(sender_ray)
    draw = replay.draw(
        sweep - 1, transport.sim.EXTERNAL, gate.left_slot, (gate.left,), transport.SHOTS
    )[0]
    meter = replay.draw(sweep - 1, transport.sim.READER, 0, (center,), 24).reshape(2, 12)[:, p]

    def read_probability(turn):
        delivered = turn @ center_ray
        return float(np.clip(1 - np.sum(abs(delivered[[0, 3]]) ** 2), 0, 1))

    clicks = [
        read_probability(transport.sim.rotation(gate.p, gate.q, count))
        for count in range(transport.SHOTS + 1)
    ]

    def read(candidate, hold=False):
        probability = float(transport.probability(center_ray, candidate))
        mask = int((draw < probability) @ transport.SHOT_BITS)
        p_click = clicks[0 if hold else mask.bit_count()]
        marginal = (
            clicks[0] if hold else sum(
                comb(transport.SHOTS, count)
                * probability**count
                * (1 - probability)**(transport.SHOTS - count)
                * value
                for count, value in enumerate(clicks)
            )
        )
        return {
            "posted_sign_bank": mask,
            "polarization_clicks": (meter < p_click).astype(int).tolist(),
            "negative_probability": round(probability, 12),
            "marginal_polarization_probability": round(marginal, 12),
        }

    readings = {
        "native_waiting": read(sender_ray),
        "same_sector_as_native_writer_rotated": read(phase_blind),
        "aligned_to_receiver": read(aligned),
        "orthogonal_to_receiver": read(crossed),
        "orthogonal_with_turn_held": read(crossed, hold=True),
    }
    matched, written, held = (readings[key] for key in (
        "aligned_to_receiver", "orthogonal_to_receiver", "orthogonal_with_turn_held"
    ))
    assert matched["posted_sign_bank"] == 0 and written["posted_sign_bank"] != 0
    assert written["posted_sign_bank"] == held["posted_sign_bank"]
    assert matched["polarization_clicks"] == held["polarization_clicks"]
    assert matched["marginal_polarization_probability"] == held["marginal_polarization_probability"]
    if gate.antipodal:
        assert set(clicks) == {clicks[0]}
    else:
        assert readings["native_waiting"] == readings["same_sector_as_native_writer_rotated"]
    return {
        "elapsed_sweep": sweep,
        "center_port": p,
        "sender_port": q,
        "sender_owner_offset": sender - center,
        "antipodal": gate.antipodal,
        "arms": readings,
    }


def distance_two_challenges(replay, baseline, center, core):
    banks, clicks, waiting = baseline
    home = replay.index[center]
    launch = transport.LAUNCH
    rows = []
    for source in sorted(owner for owner in core if core[owner] == 2):
        gates = [g for g in replay.gateways if source in (g.left, g.right)
                 and core.get(g.other(source)) == 1]
        [gate] = gates
        neighbor = gate.other(source)
        receive_port, send_port = gate.port_at(neighbor), gate.port_at(source)
        target = replay.index[neighbor]
        emitter = replay.index[source]
        ray = waiting[launch - 1, target, receive_port]
        codes = (ray, transport.orthogonal(ray))

        def perform(prepared):
            def inject(sweep, stocks, _banks):
                if sweep == launch:
                    stocks[emitter, send_port] = prepared

            return replay.run(inject, baseline=baseline)

        a, b = [perform(code) for code in codes]
        gate_slot = 30 + gate.slot_at(neighbor)
        at_target = [int(run[0][launch - 1, target, gate_slot]) for run in (a, b)]
        assert at_target[0] == 0 and at_target[1] != 0
        for observed in (a, b):
            np.testing.assert_array_equal(banks[:, home, :30], observed[0][:, home, :30])
            np.testing.assert_array_equal(clicks[:, home], observed[1][:, home])
        different = np.argwhere(a[0][launch - 1:, home, 30:] != b[0][launch - 1:, home, 30:])
        first = None
        if len(different):
            step, slot = (int(value) for value in different[0])
            first = {
                "sweep": launch + step,
                "center_external_slot": slot,
                "two_center_sign_banks": [
                    int(run[0][launch + step - 1, home, 30 + slot]) for run in (a, b)
                ],
            }
        rows.append({
            "source_owner_offset": source - center,
            "intermediate_owner_offset": neighbor - center,
            "first_gate_antipodal": gate.antipodal,
            "intermediate_owner_sign_banks": at_target,
            "center_bank_differences": len(different),
            "first_center_bank_difference": first,
            "center_material_and_clocks_unchanged": True,
        })
    return rows


def run(folder, protocol_path):
    exported, clock, hashes = transport.archive_inputs(folder)
    [observer] = exported["owners"]
    center = int(observer["owner"])
    assert clock["owner"] == str(center)
    assert exported["run"]["topology_digest"] == clock["topology_digest"]
    protocol = transport.sim.read_protocol(protocol_path)
    owners, core, inner, _, outgoing, active_peer = transport.local_cut(protocol, center)
    replay = transport.Replay(owners, inner)
    baseline = replay.run()
    home = replay.index[center]
    history = observer["history"][:transport.RETURN_2T]
    np.testing.assert_array_equal(baseline[0][:, home], [row["sign_banks"] for row in history])
    np.testing.assert_array_equal(
        baseline[1][:, home], [[row["click_word_A"], row["click_word_B"]] for row in history]
    )
    direct = []
    for sweep in PROBE_CUTS:
        known = history[sweep - 1]
        for gate in outgoing:
            measured = direct_records(replay, baseline[2], center, gate, sweep)
            inherited = measured["arms"]["native_waiting"]
            assert inherited["posted_sign_bank"] == known["sign_banks"][30 + gate.slot_at(center)]
            p = gate.port_at(center)
            assert inherited["polarization_clicks"] == [
                (known[name] >> p) & 1 for name in ("click_word_A", "click_word_B")
            ]
            direct.append(measured)
    return {
        "protocol_sha256": sha256(protocol_path.read_bytes()).hexdigest(),
        "record_sha256": hashes["center.records.json"],
        "clock_sha256": hashes["center.clock.json"],
        "topology_digest": exported["run"]["topology_digest"],
        "center": str(center),
        "probe_clock_reference_visits": {
            str(sweep): clock["clock_port_reference_visits_by_sweep"][sweep - 1]
            for sweep in PROBE_CUTS
        },
        "direct_gateway_results": direct,
        "distance_two_challenges": distance_two_challenges(replay, baseline, center, core),
        "registered_owner_causal_scope": transport.causal_scope(
            inner, outgoing, center, active_peer
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(args.archive_directory, args.protocol), indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise SystemExit("Inward-tag replay differs from the receipt")
    print(encoded, end="")


if __name__ == "__main__":
    main()
