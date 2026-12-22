"""Check a passive capacity bound and explicit native record writers at LSS202."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
from unittest.mock import patch

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.sector_scan.__main__ import (
    read_inputs,
)
from model.experiments.mamenas_visser_formation import dynamic_slice as formation
from model.experiments.mamenas_visser_formation.reader import peer


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[2]
ARCHIVE = OPENWAVE / "submission_readiness/new_material/archive_data"
RUN = OPENWAVE / "row_11/large_slice/aws_1000_sweep_run.json"
CORE = 1
SWEEPS = 3


def digest(payload):
    return sha256(payload).hexdigest()


def complete_read_probabilities(cells, bank_count):
    missing = Fraction(1, 2 ** (formation.SHOTS * bank_count))
    first = cells * missing
    second = cells * (cells - 1) * missing**2 / 2
    return 1 - first, 1 - first + second


def bank_budget(cells):
    # Certify the first all-word decode with no reported erasure. The two
    # Bonferroni bounds avoid constructing the exponentially large codebook.
    budget = 1
    while complete_read_probabilities(cells, budget)[0] < Fraction(99, 100):
        budget += 1
    previous = complete_read_probabilities(cells, budget - 1)[1]
    current = complete_read_probabilities(cells, budget)[0]
    assert previous < Fraction(99, 100) <= current
    return {
        "enabled_cells": str(cells),
        "minimum_eight_shot_banks_for_99_percent_complete_read": budget,
        "previous_budget_success_ceiling": float(previous),
        "sufficient_budget_success_floor": float(current),
    }


def selectable_seams(word):
    return tuple(
        index for index, (a, b) in enumerate(candidate.LABELLING)
        if ((word >> a) ^ (word >> b)) & 1
    )


def selectable_replay(samples):
    # The two locally commissioned receiver ports each belong to only one
    # of the sender's two offered seams. Only a completed negative bank is
    # posted. The receiver projects to its own two addressed fields.
    trials = 65_536
    rng = np.random.default_rng(281202)
    results = []
    for sample in samples:
        word = sample["source_word"]
        seams = [candidate.LABELLING[i] for i in selectable_seams(word)[:2]]
        private_ports = [min(set(seams[bit]) - set(seams[1 - bit])) for bit in (0, 1)]
        for bit, (left, right) in enumerate(seams):
            stocks = [formation.Y if (word >> p) & 1 else formation.X for p in (left, right)]
            for count in range(formation.SHOTS + 1):
                rotated = [formation.rotation(left, right, count) @ stock for stock in stocks]
                assert abs(np.vdot(*rotated)) < 1e-13
            uniforms = rng.random((trials, 4, formation.SHOTS))
            probability = (1 - abs(np.vdot(*stocks)) ** 2) / 2
            negative_counts = np.count_nonzero(uniforms < probability, axis=2)
            accepted = negative_counts > 0
            # Only banks through the first accepted one are booked. Later
            # draws are unused and excluded from the observation.
            first = np.where(accepted.any(axis=1), np.argmax(accepted, axis=1), 4)
            receipts = np.zeros((trials, 2), dtype=bool)
            receipts[:, bit] = first < 4
            decoded = np.select((receipts[:, 0], receipts[:, 1]), (0, 1), default=-1)
            wrong = np.count_nonzero((decoded >= 0) & (decoded != bit))
            assert wrong == 0
            results.append({
                "owner": sample["owner"],
                "sent_bit": bit,
                "exclusive_receiver_port": private_ports[bit],
                "starts": trials,
                "first_acknowledgement_in_each_bank": np.bincount(first, minlength=5)[:4].tolist(),
                "all_erasure_records": int(np.count_nonzero(decoded < 0)),
                "all_erasures_if_opening_bank_is_reused": int(np.count_nonzero(~accepted[:, 0])),
                "wrong_nonerasures": int(wrong),
            })
    return results


def archived_capacity(topology_path, words_path, run):
    _, _, histogram = read_inputs(topology_path, words_path, run)
    all_zero, all_one = int(histogram[0]), int(histogram[-1])
    total = int(np.sum(histogram))
    enabled = total - all_zero - all_one
    return {
        "topology_digest": run["topology_digest"],
        "owner_order_sha256": run["records_sha256"]["owner_bytes"],
        "sector_words_sha256": run["records_sha256"]["words"],
        "core_owners": total,
        "all_zero_cell_words": all_zero,
        "all_one_cell_words": all_one,
        "enabled_cells": enabled,
        "collected_ledger_writable_bits_on_completed_trials": enabled,
        "collected_ledger_writable_nats_on_completed_trials": enabled * math.log(2),
        "collected_checkpoint_fresh_bank_bits_per_sweep": enabled * formation.SHOTS,
        "finite_reliable_writer": bank_budget(enabled),
    }


def passive_replay(layout, level, center, archive):
    native_words = formation.source_words(level, layout.owners, "native")
    actual = formation.evolve(layout, level, CORE, SWEEPS, formation.wide_draws(level))
    center_index = actual["owners"].index(center)
    assert actual["words"][center_index] == archive["sector_word"]
    for index, sweep in enumerate(archive["history"][:SWEEPS]):
        assert index + 1 == sweep["sweep"]
        assert actual["sign_banks"][index, center_index].tolist() == sweep["sign_banks"]
        assert actual["click_words"][index, center_index].tolist() == [
            sweep["click_word_A"], sweep["click_word_B"],
        ]

    def quiet_draw(sweep, family, slot, owners, count):
        return np.full((len(owners), count), 0.75)

    # Center tags held fixed. Change all three neighbors' tag words before
    # preparation. The all-positive continuation stays in the support of both.
    visible = layout.distance <= CORE
    neighbors = visible & (layout.distance > 0)
    changed_words = native_words.copy()
    changed_words[neighbors] ^= 4095
    with patch.object(formation, "source_words", return_value=changed_words):
        changed = formation.evolve(layout, level, CORE, SWEEPS, quiet_draw)
    original = formation.evolve(layout, level, CORE, SWEEPS, quiet_draw)
    for key in ("sign_banks", "click_words"):
        assert not np.any(original[key])
        assert np.array_equal(original[key], changed[key])
    assert np.count_nonzero(original["words"] != changed["words"]) == 3
    assert original["words"][center_index] == changed["words"][center_index]

    # A separate branch changes a shared conditional record. Each chosen
    # physical seam has opposite heralds and uses a fresh, addressed bank.
    expected = {}
    for owner, word in zip(actual["owners"], actual["words"]):
        unlike = selectable_seams(int(word))
        if unlike:
            expected[owner] = (unlike[0], 0xA5 ^ len(expected))

    def bank_draw(sweep, family, slot, owners, count):
        values = quiet_draw(sweep, family, slot, owners, count)
        if sweep == 0 and family == formation.INTERNAL:
            for index, owner in enumerate(owners):
                match = expected.get(owner)
                if match is not None and match[0] == slot:
                    for bit in range(count):
                        if match[1] >> bit & 1:
                            values[index, bit] = 0.25
        return values

    writes = formation.evolve(layout, level, CORE, SWEEPS, bank_draw)
    samples = []
    for index, owner in enumerate(actual["owners"]):
        if owner not in expected:
            continue
        seam, written_bank = expected[owner]
        actual_bank = int(actual["sign_banks"][0, index, seam])
        assert int(writes["sign_banks"][0, index, seam]) == written_bank
        assert int(original["sign_banks"][0, index, seam]) == 0
        samples.append({
            "owner": str(owner),
            "source_word": int(actual["words"][index]),
            "designated_internal_seam": seam,
            "native_first_bank": actual_bank,
            "changed_draw_first_bank": written_bank,
        })
    distinct_readers = len(actual["owners"])
    return {
        "center_sweeps_matched": SWEEPS,
        "center_comparison_banks_matched": SWEEPS * 33,
        "center_detector_bits_matched": SWEEPS * 24,
        "certified_core_owners": distinct_readers,
        "included_halo_owners": len(layout.owners),
        "core_words_changed_in_passive_collision": 3,
        "common_sign_banks_in_passive_collision": SWEEPS * 33 * distinct_readers,
        "common_detector_bits_in_passive_collision": SWEEPS * 24 * distinct_readers,
        "eligible_sample_owners": len(samples),
        "conditional_federated_native_checkpoint_bits_per_sweep": formation.SHOTS * len(samples),
        "conditional_completed_federated_writer_bits": len(samples),
        "designated_site_samples": samples,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--topology", type=Path)
    parser.add_argument("--words", type=Path)
    args = parser.parse_args()
    if (args.topology is None) != (args.words is None):
        parser.error("Provide both --topology and --words for the complete core census")
    protocol = formation.read_protocol(args.protocol)
    raw = (args.archive / "center.records.json").read_bytes()
    manifest = dict(
        reversed(line.split("  ", 1))
        for line in (args.archive / "archive.sha256").read_text().splitlines()
    )
    assert manifest["center.records.json"] == digest(raw)
    export = json.loads(raw)
    run = json.loads(RUN.read_text())["summary"]
    assert export["run"]["topology_digest"] == run["topology_digest"]
    assert export["run"]["sweeps"] == run["sweeps"] == 1000
    archive, = export["owners"]
    center = int(archive["owner"])
    level = export["run"]["level"]
    assert level == 202
    gateways = formation.certified_gateways(protocol, level)
    layout = formation.build_slice(protocol, level, center, CORE + SWEEPS, gateways)
    assert {owner for owner, radius in zip(layout.owners, layout.distance) if radius == 1} == {
        peer(protocol, level, center, slot)[0] for slot in range(3)
    }
    eligible_counts = [len(selectable_seams(word)) for word in range(4096)]
    assert eligible_counts[0] == eligible_counts[-1] == 0
    assert min(eligible_counts[1:-1]) == 5
    local = passive_replay(layout, level, center, archive)
    result = {
        "center_source_sha256": digest(raw),
        "registered_protocol_sha256": digest(args.protocol.read_bytes()),
        "level": level,
        "local_replay": local,
        "selectable_writer_simulated_counts": selectable_replay(local["designated_site_samples"]),
        "whole_level_202_bank_budget_if_every_cell_eligible": bank_budget(20 * 4**level),
        "min_unlike_seams_over_all_nonconstant_cell_words": min(eligible_counts[1:-1]),
        "ideal_fair_ensemble_eligible_fraction": "2047/2048",
        "mean_writable_nats_per_cell_in_ideal_fair_ensemble_with_complete_ledger":
            2047 / 2048 * math.log(2),
    }
    if args.topology is not None:
        result["complete_core_census"] = archived_capacity(args.topology, args.words, run)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
