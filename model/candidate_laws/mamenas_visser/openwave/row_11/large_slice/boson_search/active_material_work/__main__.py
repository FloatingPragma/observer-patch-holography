"""Recreate an active optical receiver from its recorded gateway counts and audit its work."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...mass_calibration_leptons.bridge_work import COLD_STORE
from .. import active_propagation_lags as archived
from ..native_absorption.__main__ import meter, transitions
from ..two_hop_work.__main__ import calibration


OUT = Path(__file__).with_name("receipt.json")
DESIGN = Path(__file__).with_name("design.json")
ROWS = (9322116, 9322124)  # receiver then donor, in the booked orientation
PORTS = (8, 10)
TOL = 2e-12
BITS = 1 << np.arange(12)


def geometry():
    packet = json.loads(archived.SOURCE.read_bytes())
    indices = [next(i for i, owner in enumerate(packet["owners"]) if owner["row"] == r) for r in ROWS]
    owners = [packet["owners"][i] for i in indices]
    addresses = tuple(int(o["address"]) for o in owners)
    words = np.array([o["sector_word"] for o in owners])
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), words)
    links = packet["reciprocal_links_low_high_slot_back_port_backport_active"]
    active, = [e for e in links if e[:2] == indices and e[-1]]
    assert active[4:6] == list(PORTS)
    boundary = [e for e in links if len(set(indices).intersection(e[:2])) == 1]
    assert len(boundary) == 4 and all(not e[-1] for e in boundary)
    for _, _, _, _, p, q, _ in boundary:
        bank = archived.rotation_bank(p, q)
        np.testing.assert_allclose(bank, np.broadcast_to(np.eye(3), bank.shape), atol=TOL, rtol=0)

    lo, hi = packet["row_span"]
    cuts = np.array(ROWS) - lo
    ranges = {}
    for key, entry in packet["retrieved"].items():
        raw = bytes.fromhex(entry["hex"])
        assert len(raw) == entry["byte_count"] and sha256(raw).hexdigest() == entry["sha256"]
        ranges[key] = raw
    assert [int.from_bytes(ranges["owners"][52*i:52*(i+1)], "big") for i in cuts] == list(addresses)
    np.testing.assert_array_equal(words, np.frombuffer(ranges["words"], "<u2")[cuts])
    dates = sorted(int(key.split("-")[1]) for key in ranges if key.startswith("signs-"))
    posted = {
        sweep: (
            np.frombuffer(ranges[f"signs-{sweep}"], "u1").reshape(hi-lo+1, 33)[cuts],
            np.frombuffer(ranges[f"clicks-{sweep}"], "<u2").reshape(hi-lo+1, 2)[cuts],
        )
        for sweep in dates
    }
    return owners, addresses, words, active[2:4], posted


def local_pass(rays, tags, turns, draws, order, *, park=None):
    banks = np.zeros((len(rays), len(law.LABELLING)), np.uint8)
    for seam in order:
        p, q = law.LABELLING[seam]
        overlap = np.einsum("ij,ij->i", rays[:, p], rays[:, q]) * (tags[:, p] == tags[:, q])
        signs = draws[:, seam] < np.clip((1 - overlap**2) / 2, 0, 1)[:, None]
        banks[:, seam] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
        counts = signs.sum(axis=1)
        for port in (p, q):
            if park is not None and (seam, port) == park:
                # The peer is never parked. Keep its explicit local turn.
                rays[0, port] = turns[seam, counts[0], tags[0, port]] @ rays[0, port]
            else:
                rays[:, port] = (turns[seam, counts, tags[:, port]] @ rays[:, port, :, None])[..., 0]
    return banks


def pair_booking(rays, turns, draws):
    stock = rays[np.arange(2), PORTS].copy()
    probability = np.clip((1 - float(stock[0] @ stock[1])**2) / 2, 0, 1)
    (word,) = np.packbits(draws < probability, bitorder="little")
    rays[np.arange(2), PORTS] = stock @ turns[int(word).bit_count()].T
    return int(word), stock


def meter_tables(bases, turns):
    local = []
    for basis in bases:
        local.append(np.array([basis.conj().T @ u @ basis for u in turns]))
    tables = []
    for side, matrix in enumerate(local):
        channel = []
        for turn in matrix:
            positive_change = np.zeros(3)
            jumps = transitions(turn)
            assert set(jumps) == {0, 1, 2}
            assert all(sum(p for _, _, p in row) > 1 - TOL for row in jumps.values())
            for initial, row in jumps.items():
                for final, store, prob in row:
                    assert final - initial == COLD_STORE - store
                    if (final - initial) * (1 if side == 0 else -1) > 0:
                        positive_change[initial] += prob
            channel.append(positive_change)
        tables.append(np.array(channel))
    return tables


def record(normal, altered, normal_word, altered_word, bases, tables):
    normal_rungs = [np.abs(b.conj().T @ u)**2 for b, u in zip(bases, normal, strict=True)]
    altered_rungs = [np.abs(b.conj().T @ u)**2 for b, u in zip(bases, altered, strict=True)]
    normal_count, altered_count = int(normal_word).bit_count(), int(altered_word).bit_count()
    normal_gain, normal_loss = [float(t[normal_count] @ p) for t, p in zip(tables, normal_rungs, strict=True)]
    altered_gain, altered_loss = [float(t[altered_count] @ p) for t, p in zip(tables, altered_rungs, strict=True)]
    return [normal_word, altered_word, round(normal_gain * normal_loss, 10), round(altered_gain * altered_loss, 10)]


def run():
    design = json.loads(DESIGN.read_bytes())
    source_hash = sha256(archived.SOURCE.read_bytes()).hexdigest()
    assert source_hash == design["archive_sha256"]
    owners, addresses, words, slots, posted = geometry()
    (peer_basis, peer_read), (source_basis, source_read) = map(calibration, owners)
    assert peer_read["model_gap_rad"] == source_read["model_gap_rad"]
    bases = (peer_basis, source_basis)
    internal = np.array([archived.rotation_bank(*e) for e in law.LABELLING])
    gateway = archived.rotation_bank(*PORTS)[:, 0]
    tags = (words[:, None] >> np.arange(12)) & 1
    np.testing.assert_array_equal(tags[np.arange(2), PORTS], 0)
    tables = meter_tables(bases, gateway)

    # The positive control matches the two local rung charts by installation.
    # A blank uses the same retained instrument without the excited source.
    ground = np.eye(3)[0]
    pulse = np.einsum("i,j,k->ijk", ground, np.eye(3)[1], ground)
    blank = np.einsum("i,j,k->ijk", ground, ground, ground)
    controls = {}
    for label, stock in (("pulse", pulse), ("blank", blank)):
        panels = [meter(stock, source_basis.conj().T @ u @ source_basis, True) for u in gateway]
        probability = [round(p["positive_corrected"], 12) for p in panels]
        assert probability == [0.5 if label == "pulse" else 0.] * len(gateway)
        controls[label] = probability

    rng = sim.wide_draws(202)
    rays = np.broadcast_to(ground, (2, 12, 3)).copy()
    starts = set(design["held_sweeps"])
    horizon = design["appointments_per_start"]
    assert len(starts) and max(starts) + horizon - 1 <= 1000
    assert not set(range(501, 986, 16)).intersection(starts)
    assert all(date % 2 == 1 for date in starts)
    read_shots = design["independent_readout_shots"]
    stations = [np.random.default_rng(seed) for seed in design["independent_readout_seeds"]]
    probability_margin = np.sqrt(np.log(2 * len(stations) * len(starts) * horizon * 2 * 3 / .01)
                                 / (2 * read_shots))
    # Each arm's three outcome bounds contribute one probability margin
    # apiece to the error of the two-arm total-variation comparison.
    distance_margin = 3 * probability_margin
    donor_park = max(i for i, pair in enumerate(law.LABELLING) if PORTS[1] in pair)
    assert law.LABELLING[donor_park] == tuple(design["source_internal_seam"])
    clock_port = owners[0]["internal_clock_port"]
    clock_seams = [i for i, edge in enumerate(law.LABELLING) if clock_port in edge]
    contrast = np.arange(5) / 2
    visits = np.sqrt(contrast * (4 + contrast) / 12)
    start = None
    records = []
    for sweep in range(1, 1001):
        t = sweep - 1
        local_draws = np.stack([rng(t, sim.INTERNAL, edge, addresses, 8) for edge in range(30)], axis=1)
        gateway_draws = rng(t, sim.EXTERNAL, slots[0], (addresses[0],), 8)[0]
        local_order = range(30) if sweep % 2 else range(29, -1, -1)
        if sweep in starts:
            start = sweep
            parked = rays.copy()
            shadow = rays[0:1].copy()
            fixed = shadow.copy()
            records.append({"start": start, "rows": []})
            elapsed = np.zeros(2)
        bank = local_pass(rays, tags, internal, local_draws, local_order)
        word, before = pair_booking(rays, gateway, gateway_draws)
        if sweep in posted:
            kept_bank, kept_clicks = posted[sweep]
            np.testing.assert_array_equal(kept_bank[:, :30], bank)
            np.testing.assert_array_equal(kept_bank[np.arange(2), 30+np.array(slots)], word)
            draws = rng(t, sim.READER, 0, addresses, 24).reshape(2, 2, 12)
            np.testing.assert_array_equal((draws < 1-rays[:, None, :, 0]**2) @ BITS, kept_clicks)
        if start is None or sweep - start >= horizon:
            continue
        park = (donor_park, PORTS[1]) if sweep == start else None
        parked_bank = local_pass(parked, tags, internal, local_draws, local_order, park=park)
        altered_word, altered_before = pair_booking(parked, gateway, gateway_draws)

        # These two receiving copies have neither a donor nor a comparator.
        # They see only the offered local draws and the posted gateway words.
        shadow_bank = local_pass(shadow, tags[:1], internal, local_draws[:1], local_order)
        fixed_bank = local_pass(fixed, tags[:1], internal, local_draws[:1], local_order)
        np.testing.assert_array_equal(shadow_bank[0], parked_bank[0])
        np.testing.assert_array_equal(fixed_bank[0], bank[0])
        shadow[0, PORTS[0]] = gateway[altered_word.bit_count()] @ shadow[0, PORTS[0]]
        fixed[0, PORTS[0]] = gateway[word.bit_count()] @ fixed[0, PORTS[0]]
        np.testing.assert_allclose(shadow[0], parked[0], atol=TOL, rtol=0)
        np.testing.assert_allclose(fixed[0], rays[0], atol=TOL, rtol=0)
        draws = rng(t, sim.READER, 0, (addresses[0],), 24).reshape(2, 12)
        for recreation, live in ((shadow, parked), (fixed, rays)):
            np.testing.assert_array_equal(draws < 1-recreation[0, :, 0]**2, draws < 1-live[0, :, 0]**2)
        live_rungs = abs(peer_basis.conj().T @ rays[0, PORTS[0]])**2
        parked_rungs = abs(peer_basis.conj().T @ parked[0, PORTS[0]])**2
        read_laws = np.stack((live_rungs, parked_rungs))
        read_laws /= read_laws.sum(axis=1, keepdims=True)
        counts = np.array([station.multinomial(read_shots, read_laws) for station in stations])
        np.testing.assert_array_less(abs(counts / read_shots - read_laws[None]), probability_margin)
        row = record(before, altered_before, word, altered_word, bases, tables)
        row.append(round(float(abs(live_rungs - parked_rungs).sum() / 2), 10))
        row.append(counts.tolist())
        for arm, books in enumerate((bank, parked_bank)):
            elapsed[arm] += sum(visits[min(int(books[0, i]).bit_count(), 4)] for i in clock_seams)
        row.append(np.round(elapsed, 9).tolist())
        records[-1]["rows"].append(row)

    all_rows = [row for trial in records for row in trial["rows"]]
    assert len(all_rows) == len(starts) * horizon
    assert max(r[4] for r in all_rows) > 0.01
    assert max(r[2] for r in all_rows) > 0.0001
    resolved = []
    for row in all_rows:
        bank = np.array(row[5])
        measured = abs(bank[:, 0] - bank[:, 1]).sum(axis=1) / (2 * read_shots)
        resolved.append(bool(np.all(measured > distance_margin)))
    assert any(resolved)
    return {"source_sha256": source_hash, "design_sha256": sha256(DESIGN.read_bytes()).hexdigest(),
            "receiver_donor_rows": list(ROWS), "receiver_donor_ports": list(PORTS),
            "receiver_reference_clock_port": clock_port,
            "archive_dates_replayed": sorted(posted),
            "original_distinct_sign_bits_verified": 8 * (2 * 30 + 1) * len(posted),
            "original_terminal_bits_verified": 48 * len(posted), "calibration": [peer_read, source_read],
            "held_appointments": len(all_rows),
            "appointments_with_changed_receiver_level_law": sum(r[4] > 1e-9 for r in all_rows),
            "starts_with_changed_receiver_level_law": sum(any(r[4] > 1e-9 for r in t["rows"]) for t in records),
            "maximum_receiver_level_total_variation": max(r[4] for r in all_rows),
            "independent_receiver_readout": {"shots_per_station_arm_and_appointment": read_shots,
                                             "simultaneous_99_total_variation_margin":
                                             round(float(distance_margin), 10),
                                             "appointments_resolved_by_both_stations": sum(resolved)},
            "maximum_normal_raw_paired_loss_and_gain_chance": max(r[2] for r in all_rows),
            "receiver_record_laws_reproduced_by_posted_words": len(all_rows),
            "maximum_corrected_paired_loss_and_gain_chance": 0.,
            "retained_matched_rung_control_over_all_posted_counts": controls,
            "row_order": ["live_word", "parked_word", "live_raw_joint_loss_and_gain_probability",
                          "parked_raw_joint_loss_and_gain_probability", "receiver_level_total_variation",
                          "counts_by_station_arm_and_rung", "elapsed_receiver_reference_visits_live_and_parked"],
            "trials": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(OUT.read_bytes()):
        raise SystemExit("Active material work differs from the pinned receipt")
    print({key: value for key, value in result.items() if key not in ("trials", "calibration")})
