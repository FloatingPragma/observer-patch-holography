"""Regressions for the original retained count stream and its signed addresses."""

from hashlib import sha256
import json

from model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes import __main__ as primary
from model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes.portability import replay


def test_sparse_retained_stream_recovers_the_signed_banks_for_both_labs():
    signed = json.loads((primary.HERE / "results.json").read_bytes())
    read = replay.retained_reader(replay.AcquisitionSampler, sha256())
    for seed in primary.SEEDS:
        recorded = signed["labs"][str(seed)]["boards"]["20"]["retained"]
        for winding, fresh in read(seed, 0).items():
            assert fresh["signed_histories"] == recorded[winding]["signed_histories"]
            assert fresh["controls"] == recorded[winding]["controls"]


def test_address_exchange_preserves_original_starts_but_changes_count_digest():
    signed = json.loads((primary.HERE / "results.json").read_bytes())
    assert replay.check_histograms(signed)["retained_counts_sha256"] == replay.COUNTS
    bank = signed["labs"]["300781"]["boards"]["20"]["retained"]["0"]["signed_histories"]["1"]["X"]
    key = "any_first_minus_then_plus"
    counts = primary.unpack(bank[key]).copy()
    small, large = counts.argmin(), counts.argmax()
    assert counts[small] < counts[large]
    counts[[small, large]] = counts[[large, small]]
    bank[key] = primary.packed(counts)
    assert replay.check_histograms(signed)["retained_counts_sha256"] != replay.COUNTS
