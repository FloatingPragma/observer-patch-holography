"""Replay tagged requests and echoes on the registered level-202 center."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import (
    certified_gateways,
    neighborhood,
)


RECEIPT = Path(__file__).with_name("result.json")
RUN_RECEIPT = Path(law.__file__).parent / "openwave/row_11/large_slice/aws_1000_sweep_run.json"
LEVEL = 202
LAUNCH, RETURN_T, RETURN_2T = 130, 135, 140
MIDPOINT_CUT = {RETURN_T: 133, RETURN_2T: 135}
SHOTS = sim.SHOTS
SHOT_BITS = 1 << np.arange(SHOTS)
PORT_BITS = 1 << np.arange(12)
CLOCK_SLOTS = tuple(i for i, pair in enumerate(law.LABELLING) if 0 in pair)
CLOCK_WEIGHTS = np.sqrt((np.arange(1, 5) / 2) * (4 + np.arange(1, 5) / 2) / 12)
STOCK_REPLAY_TOLERANCE = 3e-13


@dataclass(frozen=True, order=True)
class Gateway:
    left: int
    left_slot: int
    p: int
    right: int
    right_slot: int
    q: int
    antipodal: bool

    def port_at(self, owner):
        if owner == self.left:
            return self.p
        if owner == self.right:
            return self.q
        raise ValueError("Owner does not book this gateway")

    def slot_at(self, owner):
        if owner == self.left:
            return self.left_slot
        if owner == self.right:
            return self.right_slot
        raise ValueError("Owner does not book this gateway")

    def other(self, owner):
        if owner == self.left:
            return self.right
        if owner == self.right:
            return self.left
        raise ValueError("Owner does not book this gateway")


def local_cut(protocol, center):
    ports = certified_gateways(protocol, LEVEL)
    frames = law.port_vectors()

    def gateways(owner):
        for slot, port in enumerate(ports(owner)):
            other, reverse = peer(protocol, LEVEL, owner, slot)
            assert peer(protocol, LEVEL, other, reverse) == (owner, slot)
            opposite = ports(other)[reverse]
            quiet = all(np.array_equal(frame[port], -frame[opposite]) for frame in frames)
            if owner < other:
                yield Gateway(owner, slot, port, other, reverse, opposite, quiet)
            else:
                yield Gateway(other, reverse, opposite, owner, slot, port, quiet)

    # Include every material companion of the owners whose posted banks enter
    # the test. Boundaries of the retained set must have exactly zero turn.
    core = neighborhood(protocol, LEVEL, center, 2)
    enrolled = set(core)
    for owner in core:
        enrolled.update(g.other(owner) for g in gateways(owner) if not g.antipodal)
    gateway_set = {g for owner in enrolled for g in gateways(owner)}
    inner = sorted(g for g in gateway_set if {g.left, g.right} <= enrolled)
    outer = sorted(gateway_set.difference(inner))
    assert all(g.antipodal for g in outer)
    for gate in gateway_set:
        if gate.antipodal:
            for count in range(SHOTS + 1):
                np.testing.assert_array_equal(sim.rotation(gate.p, gate.q, count), np.eye(6))

    outgoing = [g for g in inner if center in (g.left, g.right)]
    neighbor, = (g.other(center) for g in outgoing if not g.antipodal)
    component = {center, neighbor}
    assert all(
        g.antipodal for g in gateway_set if len({g.left, g.right} & component) == 1
    )
    assert all(
        not (g.left in core and core[g.left] <= 1)
        and not (g.right in core and core[g.right] <= 1)
        for g in outer
    )
    return sorted(enrolled), core, inner, outer, outgoing, neighbor


def clock_counts(banks):
    counts = np.array([
        [min(int(row[slot]).bit_count(), 4) for slot in CLOCK_SLOTS]
        for row in banks
    ])
    return np.cumsum(
        np.stack([(counts == k).sum(axis=1) for k in range(1, 5)], axis=1), axis=0
    )


def causal_scope(inner, outward, center, active_neighbor):
    center_receivers = {center} | {gate.other(center) for gate in outward}
    source_material = {center, active_neighbor}
    outward_owners = source_material | {
        owner
        for g in inner if {g.left, g.right} & source_material
        for owner in (g.left, g.right)
    }
    inbound_origins = center_receivers.copy()
    while True:
        expanded = inbound_origins | {
            owner
            for g in inner if not g.antipodal and {g.left, g.right} & inbound_origins
            for owner in (g.left, g.right)
        }
        if expanded == inbound_origins:
            break
        inbound_origins = expanded

    round_trip = outward_owners & inbound_origins
    assert round_trip == center_receivers
    return {
        "outbound_owner_offsets_allowing_local_sector_changes": sorted(
            owner - center for owner in outward_owners
        ),
        "inbound_origin_offsets_allowing_local_sector_changes": sorted(
            owner - center for owner in inbound_origins
        ),
        "two_way_owner_offsets": sorted(owner - center for owner in round_trip),
    }


def probability(left, right):
    return np.clip((1 - abs(np.sum(left.conj() * right, axis=-1)) ** 2) / 2, 0, 1)


def orthogonal(reference):
    offset = 3 if np.linalg.norm(reference[3:]) > 0.5 else 0
    trial = np.zeros(6, dtype=complex)
    trial[offset + int(np.argmin(abs(reference[offset:offset + 3])))] = 1
    trial -= np.vdot(reference, trial) * reference
    return trial / np.linalg.norm(trial)


class Replay:
    def __init__(self, owners, gateways):
        self.owners = tuple(owners)
        self.words = sim.source_words(LEVEL, self.owners, "native")
        self.index = {owner: i for i, owner in enumerate(owners)}
        self.gateways = gateways
        self.draw = sim.wide_draws(LEVEL)

    def run(self, intervention=None, *, baseline=None):
        seats = len(self.owners)
        if baseline is None:
            sectors = (self.words[:, None] >> np.arange(12)) & 1
            stocks = np.where(sectors[..., None], sim.Y, sim.X).astype(complex)
            banks = np.zeros((RETURN_2T, seats, 33), dtype=np.uint8)
            clicks = np.zeros((RETURN_2T, seats, 2), dtype=np.uint16)
            waiting = np.empty((RETURN_2T, seats, 12, 6), dtype=complex)
            first_sweep = 0
        else:
            banks, clicks, waiting = (array.copy() for array in baseline)
            first_sweep = LAUNCH - 1
            stocks = waiting[first_sweep].copy()
        for sweep in range(first_sweep, RETURN_2T):
            if baseline is None or sweep > first_sweep:
                self.internal(sweep, stocks, banks)
            waiting[sweep] = stocks
            if intervention is not None:
                intervention(sweep + 1, stocks, banks)
            for gate in self.gateways:
                a, b = self.index[gate.left], self.index[gate.right]
                prob = probability(stocks[a, gate.p], stocks[b, gate.q])
                uniforms = self.draw(sweep, sim.EXTERNAL, gate.left_slot, (gate.left,), SHOTS)[0]
                negative = uniforms < prob
                mask = negative @ SHOT_BITS
                banks[sweep, a, 30 + gate.left_slot] = mask
                banks[sweep, b, 30 + gate.right_slot] = mask
                if not gate.antipodal:
                    turn = sim.rotation(gate.p, gate.q, int(negative.sum()))
                    stocks[a, gate.p] = turn @ stocks[a, gate.p]
                    stocks[b, gate.q] = turn @ stocks[b, gate.q]
            prob = np.clip(1 - np.sum(abs(stocks[..., [0, 3]]) ** 2, axis=2), 0, 1)
            uniforms = self.draw(sweep, sim.READER, 0, self.owners, 24).reshape(seats, 2, 12)
            clicks[sweep] = (uniforms < prob[:, None, :]) @ PORT_BITS
        return banks, clicks, waiting

    def internal(self, sweep, stocks, banks):
        order = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in order:
            p, q = law.LABELLING[seam]
            prob = probability(stocks[:, p], stocks[:, q])
            uniforms = self.draw(sweep, sim.INTERNAL, seam, self.owners, SHOTS)
            negative = uniforms < prob[:, None]
            totals = negative.sum(axis=1)
            banks[sweep, :, seam] = negative @ SHOT_BITS
            for count in np.unique(totals):
                if count:
                    rows = np.flatnonzero(totals == count)
                    turn = sim.rotation(p, q, count).T
                    stocks[rows, p] = stocks[rows, p] @ turn
                    stocks[rows, q] = stocks[rows, q] @ turn


def archive_inputs(folder):
    hashes = dict(
        reversed(line.split("  ", 1)) for line in (folder / "archive.sha256").read_text().splitlines()
    )
    loaded = []
    for name in ("center.records.json", "center.clock.json"):
        payload = (folder / name).read_bytes()
        assert sha256(payload).hexdigest() == hashes[name]
        loaded.append(json.loads(payload))
    return *loaded, hashes


def public_echo(replay, gate, center, baseline, matched_waiting, deadline, arm):
    home = replay.index[center]
    other = replay.index[gate.other(center)]
    p, q = gate.port_at(center), gate.port_at(gate.other(center))
    s, t = 30 + gate.slot_at(center), 30 + gate.slot_at(gate.other(center))
    _, _, waiting = baseline
    before = waiting[LAUNCH - 1]
    request_ray = before[home, p]
    peer_reference = before[other, q]
    return_calibration = matched_waiting if arm == "matched_request" else waiting
    center_reference = return_calibration[deadline - 1, home, p]
    reply = orthogonal(center_reference)
    assert abs(np.vdot(center_reference, reply)) < 1e-12
    midpoint = MIDPOINT_CUT[deadline]
    relay_commit = {}

    def intervene(sweep, stocks, banks):
        if sweep == LAUNCH:
            stocks[home, p] = peer_reference if arm == "matched_request" else request_ray
        if sweep == midpoint:
            relay_commit["stored_request_bank"] = int(banks[LAUNCH - 1, other, t])
            relay_commit["sweep"] = sweep
        if sweep == deadline:
            committed = relay_commit["stored_request_bank"]
            stocks[other, q] = reply if arm == "echo" and committed else center_reference

    banks, clicks, contender_waiting = replay.run(intervene, baseline=baseline)
    origin_stock_change = float(np.max(abs(contender_waiting[:, home] - waiting[:, home])))
    if arm != "matched_request":
        assert origin_stock_change < STOCK_REPLAY_TOLERANCE
        np.testing.assert_allclose(
            contender_waiting[:deadline], waiting[:deadline], rtol=0,
            atol=STOCK_REPLAY_TOLERANCE,
        )
        np.testing.assert_array_equal(clicks[:, home], baseline[1][:, home])
        np.testing.assert_array_equal(banks[:, home, :30], baseline[0][:, home, :30])
        np.testing.assert_array_equal(banks[:deadline - 1, home], baseline[0][:deadline - 1, home])
    request_word = int(banks[LAUNCH - 1, other, t])
    return_word = int(banks[deadline - 1, home, s])
    assert request_word == banks[LAUNCH - 1, home, s]
    assert return_word == banks[deadline - 1, other, t]
    assert bool(request_word) == (arm != "matched_request")
    assert bool(return_word) == (arm == "echo"), (p, deadline, arm, return_word)

    counts = clock_counts(banks[:, home])
    elapsed_counts = counts[deadline - 1] - counts[LAUNCH - 1]
    cut_counts = counts[midpoint - 1] - counts[LAUNCH - 1]
    return {
        "request_word": request_word,
        "request_negative_shot_probability": float(round(
            probability(peer_reference if arm == "matched_request" else request_ray, peer_reference),
            12,
        )),
        "return_word": return_word,
        "peer_commit": relay_commit,
        "commit_origin_elapsed_reference_visits": float(round(cut_counts @ CLOCK_WEIGHTS, 12)),
        "origin_reference_visit_counts": elapsed_counts.tolist(),
        "origin_elapsed_reference_visits": float(round(elapsed_counts @ CLOCK_WEIGHTS, 12)),
        "origin_terminal_click_words": clicks[deadline - 1, home].tolist(),
        "origin_pre_gateway_stock_matches_baseline": origin_stock_change < STOCK_REPLAY_TOLERANCE,
    }


def source_change(replay, gate, center, baseline, near_owner, core):
    """Challenge the active center gateway by changing one localized sector."""
    home, near = replay.index[center], replay.index[near_owner]
    p, q = gate.port_at(center), gate.port_at(near_owner)
    named_ray = baseline[2][LAUNCH - 1, near, q]
    near_slot = 30 + gate.slot_at(near_owner)
    runs = {}
    for name, tag in (("aligned", named_ray), ("orthogonal", orthogonal(named_ray))):
        def launch(sweep, stocks, _banks):
            if sweep == LAUNCH:
                stocks[home, p] = tag

        runs[name] = replay.run(launch, baseline=baseline)
    aligned, orthogonal_run = runs["aligned"], runs["orthogonal"]
    lo, hi = (int(run[0][LAUNCH - 1, near, near_slot]) for run in (aligned, orthogonal_run))
    assert lo == 0 and hi != 0
    rows = [replay.index[owner] for owner in core if core[owner] == 2]
    np.testing.assert_array_equal(aligned[1][:, rows], orthogonal_run[1][:, rows])
    changed_public = np.argwhere(aligned[0][:, rows] != orthogonal_run[0][:, rows])
    return {
        "changed_center_port": p,
        "receiving_port": q,
        "request_words_aligned_and_orthogonal": [lo, hi],
        "distance_two_recorded_owners": len(rows),
        "distance_two_detector_words_compared": int(aligned[1][:, rows].size),
        "distance_two_detector_words_since_launch": int(aligned[1][LAUNCH - 1:, rows].size),
        "distance_two_recorded_banks_since_launch": int(aligned[0][LAUNCH - 1:, rows].size),
        "distance_two_difference_in_shared_banks": len(changed_public),
        "first_distance_two_shared_bank_difference": (
            {
                "sweep": int(changed_public[0, 0]) + 1,
                "owner": str(replay.owners[rows[changed_public[0, 1]]]),
                "bank_slot": int(changed_public[0, 2]),
            }
            if len(changed_public) else None
        ),
    }


def run(folder, protocol_path):
    exported, archived_clock, hashes = archive_inputs(folder)
    [observer] = exported["owners"]
    center = int(observer["owner"])
    assert exported["run"]["level"] == LEVEL and exported["run"]["arm"] == "native"
    assert archived_clock["owner"] == str(center)
    assert archived_clock["topology_digest"] == exported["run"]["topology_digest"]
    archival_origin = json.loads(RUN_RECEIPT.read_bytes())["summary"]
    for key in ("topology_digest", "records_sha256", "level", "sweeps", "center", "arm"):
        assert archival_origin[key] == exported["run"][key]
    assert archived_clock["source_array_hashes"] == exported["run"]["records_sha256"]
    protocol = sim.read_protocol(protocol_path)
    owners, core, inner, outer, outgoing, near_owner = local_cut(protocol, center)
    replay = Replay(owners, inner)
    home = replay.index[center]
    assert replay.words[home] == observer["sector_word"]
    baseline = replay.run()
    history = observer["history"][:RETURN_2T]
    np.testing.assert_array_equal(baseline[0][:, home], [row["sign_banks"] for row in history])
    np.testing.assert_array_equal(
        baseline[1][:, home], [[row["click_word_A"], row["click_word_B"]] for row in history]
    )
    counts = clock_counts(baseline[0][:, home])
    np.testing.assert_allclose(
        counts @ CLOCK_WEIGHTS,
        archived_clock["clock_port_reference_visits_by_sweep"][:RETURN_2T],
        atol=1e-9, rtol=0,
    )
    span_t = counts[RETURN_T - 1] - counts[LAUNCH - 1]
    span_2t = counts[RETURN_2T - 1] - counts[LAUNCH - 1]
    np.testing.assert_array_equal(span_2t, 2 * span_t)

    results = []
    for gate in outgoing:
        other = gate.other(center)
        p, q = gate.port_at(center), gate.port_at(other)
        left = (int(replay.words[home]) >> p) & 1
        right = (int(replay.words[replay.index[other]]) >> q) & 1
        if gate.antipodal:
            assert left == right
            match_reference = baseline[2][LAUNCH - 1, replay.index[other], q]

            def calibrate_matched_request(sweep, stocks, _banks):
                if sweep == LAUNCH:
                    stocks[home, p] = match_reference

            matched_waiting = replay.run(calibrate_matched_request, baseline=baseline)[2]
            windows = {}
            for deadline, scope in ((RETURN_T, "T"), (RETURN_2T, "2T")):
                gates = {
                    arm: public_echo(replay, gate, center, baseline, matched_waiting, deadline, arm)
                    for arm in ("matched_request", "withheld_reply", "echo")
                }
                np.testing.assert_array_equal(
                    gates["echo"]["origin_reference_visit_counts"],
                    gates["withheld_reply"]["origin_reference_visit_counts"],
                )
                np.testing.assert_array_equal(
                    gates["echo"]["origin_terminal_click_words"],
                    gates["withheld_reply"]["origin_terminal_click_words"],
                )
                windows[scope] = gates
        else:
            assert left != right
            windows = None
            changed = source_change(replay, gate, center, baseline, near_owner, core)
        results.append({
            "owner": str(other),
            "owner_delta": other - center,
            "origin_port": p,
            "peer_port": q,
            "antipodal": gate.antipodal,
            "origin_and_peer_sectors": [left, right],
            "windows": windows,
        })
    return {
        "protocol_sha256": sha256(protocol_path.read_bytes()).hexdigest(),
        "center_records_sha256": hashes["center.records.json"],
        "center_clock_sha256": hashes["center.clock.json"],
        "published_run_receipt_sha256": sha256(RUN_RECEIPT.read_bytes()).hexdigest(),
        "archive_topology_digest": exported["run"]["topology_digest"],
        "center": str(center),
        "center_prefix_banks_compared": RETURN_2T * 33,
        "center_prefix_detector_bits_compared": RETURN_2T * 24,
        "stock_replay_tolerance": STOCK_REPLAY_TOLERANCE,
        "launch_sweep": LAUNCH,
        "return_sweeps": {"T": RETURN_T, "2T": RETURN_2T},
        "center_clock_absolute_reference_visits_by_enrolled_sweep": {
            str(sweep): float(round(counts[sweep - 1] @ CLOCK_WEIGHTS, 12))
            for sweep in (LAUNCH, MIDPOINT_CUT[RETURN_T], RETURN_T, RETURN_2T)
        },
        "T_reference_visits": float(round(span_t @ CLOCK_WEIGHTS, 12)),
        "2T_reference_visits": float(round(span_2t @ CLOCK_WEIGHTS, 12)),
        "calendar_cut": {
            "core_radius": 2,
            "core_owners_by_distance": [list(core.values()).count(d) for d in range(3)],
            "owners_in_closed_material_replay": len(owners),
            "omitted_antipodal_gateways": len(outer),
            "center_and_active_neighbor_material_component": [str(center), str(near_owner)],
            "fixed_sector_center_outbound_shared_record_hops_upper_bound": 1,
            "sector_change_center_outbound_shared_record_hops_upper_bound": 2,
            **causal_scope(inner, outgoing, center, near_owner),
        },
        "gateway_arms": results,
        "single_local_sector_change_control": changed,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_directory", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(args.archive_directory, args.protocol), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(encoded)
    elif encoded != RECEIPT.read_text():
        raise SystemExit("Tagged center replay differs from the receipt")
    print(encoded, end="")


if __name__ == "__main__":
    main()
