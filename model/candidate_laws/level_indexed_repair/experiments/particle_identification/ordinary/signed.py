"""Measure a balanced signed intervention and a source setting on the same books."""

from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from decoder import DOORS, prefix, predict
from independent.check import lower
from measure import take

INQUIRIES = ((13, 16), (7, 10), (10, 13))


def read_delta(relay_side, words):
    payers = [sorted(DOORS[697])[w - 3] for w in bytes.fromhex(words) if w >= 3]
    early, late = INQUIRIES[relay_side]
    if payers[early - 1] == 699:
        return -1
    return 0 if payers[late - 1] == 699 else 1


def run():
    bounds = {}
    for delta in (-1, 0, 1):
        last = lower(7, delta)["rows"][-1]
        assert last["lower"] == [27] * 4
        assert last["receiverCreditsAtLeast"] >= 23
        bounds[delta] = last
    cases = {}
    for source, relay, receiver, delta in product(
        range(3), range(3), range(3), (-1, 0, 1)
    ):
        payers, words = predict(source, relay, receiver, delta)
        actual = take(
            10009, source, apparatus=(relay, receiver), relay_delta=delta, trace=True
        )
        assert words == actual["books"]["697,0"] and payers == actual["code"]
        # A paid door is an independently recorded observation at the relay.
        at_relay = bytes.fromhex(actual["books"]["650,1"])
        first_side = next(w for w in at_relay if w < 3)
        assert first_side == relay and read_delta(first_side, words) == delta
        cases[source, relay, receiver, delta] = dict(
            receiver23=prefix(words, 23), payerPair=payers
        )
    counter = defaultdict(list)
    for (source, relay, receiver, delta), case in cases.items():
        counter[relay, case["receiver23"]].append((source, receiver, delta))
    assert all(len({row[2] for row in rows}) == 1 for rows in counter.values())
    example = {}
    for delta in (-1, 0, 1):
        example[delta] = [cases[source, 2, 0, delta] for source in range(3)]
    assert example[-1][0]["payerPair"] == example[0][2]["payerPair"] == (699, 699)
    calibrated = {}
    for delta, rows in example.items():
        words = {row["receiver23"] for row in rows}
        calibrated[delta] = len(words)
    assert calibrated == {-1: 3, 0: 3, 1: 2}
    return dict(
        signedBoundaryBounds=bounds,
        signInquiries=INQUIRIES,
        nativeCases=len(cases),
        canonicalApparatus=example,
        sourceDistinctionsAtCredit23=calibrated,
    )


if __name__ == "__main__":
    target = HERE / "signed.json"
    report = json.dumps(run(), indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        target.write_text(report)
    else:
        assert target.read_text() == report
    print("Verified the signed relay measurement in all 81 native cases.")
