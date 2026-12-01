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


@pytest.mark.parametrize("full", [False, True])
def test_empty_replay_cannot_certify_any_domain(full):
    with pytest.raises(ValueError, match="coverage"):
        check({}, {}, complete=full)


def test_changed_interior_cut_is_visible_even_when_extrema_match():
    actual = records()
    expected = json.loads(RECEIPT.read_text(encoding="utf-8"))
    cuts = expected["level1"]["local_seal"]["all_disclosures"]["seal_cut_by_owner"]
    owner = next(i for i, cut in enumerate(cuts) if min(cuts) < cut < max(cuts) - 1)
    cuts[owner] += 1
    with pytest.raises(ValueError, match="receipt"):
        check(actual, expected, complete=False)


def test_matching_receipt_cannot_certify_a_changed_load():
    forged = {"level1": json.loads(RECEIPT.read_text(encoding="utf-8"))["level1"]}
    forged["level1"]["packet_fifo"]["changed_loads"] = 1
    with pytest.raises(ValueError, match="agreement"):
        check(forged, forged, complete=False)
