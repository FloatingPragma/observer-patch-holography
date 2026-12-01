import json

import pytest

from .replay import RECEIPT, check, records


def test_published_local_seal_runs_match_receipt():
    receipt = json.loads(RECEIPT.read_text(encoding="utf-8"))
    expected = []
    for level in (1, 2):
        sphere = receipt[f"level{level}"]
        for key, label in (("all_disclosures", "Complete"), ("withheld_disclosure", "Slot withheld")):
            row = sphere["local_seal"][key]
            cuts = ("none" if row["earliest_seal"] is None
                    else f"{row['earliest_seal']:,}–{row['last_seal']:,}")
            expected.append(f"| Level {level} | {label} | {row['sealed_readers']} of {sphere['receivers']} "
                            f"| {cuts} | {row['broadcasts_after_sender_seal']:,} | {row['directed_packets']:,} |")
    text = RECEIPT.with_name("README.md").read_text(encoding="utf-8")
    assert [line for line in text.splitlines() if line.startswith(("| Level 1 |", "| Level 2 |"))] == expected


def test_offline_observer_histories_and_packet_bound():
    actual = records()
    expected = json.loads(RECEIPT.read_text(encoding="utf-8"))
    check(actual, expected, complete=False)
    assert actual["level1"]["any_predecessor"]["witness"]["confined_entries"] == 13
    with pytest.raises(ValueError, match="coverage"):
        check(actual, expected, complete=True)
    expected["level1"]["packet_fifo"]["changed_loads"] = False
    with pytest.raises(ValueError, match="receipt"):
        check(actual, expected, complete=False)
