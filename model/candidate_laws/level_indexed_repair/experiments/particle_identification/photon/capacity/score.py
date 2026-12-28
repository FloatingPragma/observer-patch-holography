"""Read each detector's journal and score it against the upstream receipts."""

from collections import Counter
from fractions import Fraction
import json
from pathlib import Path


def success(outcomes):
    # Each of three equally frequent labels occurs once. An optimal guess
    # on an equivalence class gets exactly one of its labels right.
    return Fraction(len(set(outcomes)), len(outcomes))


data = json.loads(Path(__file__).with_name("readings.json").read_bytes())
for name, view in data.items():
    receiver = view["receiver"]
    for seed, trial in view["trials"].items():
        full, covered, compact = [], [], []
        final_tickets = []
        for mark, run in trial["runs"].items():
            tickets = run["tickets"]
            assert len(tickets) == view["matchedTransfers"]
            issue_versions = Counter()
            credit_clocks = Counter()
            current = view["source"]
            for i, (payer, pv, side, payee, rv, c, mask) in enumerate(tickets):
                assert payer == current and 0 <= side < 3 and mask == 0
                assert payee != receiver or i == len(tickets) - 1
                issue_versions[payer] += 1
                issue_versions[payee] += 1
                credit_clocks[payee] += 1
                assert pv == issue_versions[payer] and rv == issue_versions[payee]
                assert c == credit_clocks[payee]
                current = payee
            assert current == receiver
            assert int(mark) == credit_clocks[0]
            opening, receipt = run["receiverJournal"]
            assert receipt["latestForeignCredit"] == credit_clocks[0]
            assert receipt["version"] == receipt["clock"]["credit"] == 1
            final_tickets.append(
                (tickets[-1][0], tickets[-1][2], repr(receipt["contact"]))
            )
            full.append(json.dumps([opening, receipt], sort_keys=True))
            covered.append(
                json.dumps(
                    [
                        opening,
                        {
                            k: v
                            for k, v in receipt.items()
                            if k != "latestForeignCredit"
                        },
                    ],
                    sort_keys=True,
                )
            )
            compact.append((repr(opening), run["receiverWord"]))
        assert len(set(final_tickets)) == 1
        assert success(full) == 1 and success(compact) == Fraction(1, 3)
        assert success(covered) == Fraction(trial["markHiddenSuccess"])
        assert success(trial["sameOpeningMarks"]) == Fraction(1, 3)
        print(
            name,
            seed,
            "full/clock covered/compact",
            success(full),
            success(covered),
            success(compact),
        )
