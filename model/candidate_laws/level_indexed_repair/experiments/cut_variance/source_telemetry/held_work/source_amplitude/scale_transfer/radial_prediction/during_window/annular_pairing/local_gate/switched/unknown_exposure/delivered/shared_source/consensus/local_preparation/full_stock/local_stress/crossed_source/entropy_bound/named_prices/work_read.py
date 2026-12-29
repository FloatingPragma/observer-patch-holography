"""Pair the local spending records with the actual reporting costs at both workers."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from math import prod
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
named = run_path(str(HERE / "read.py"))
PATHS = named["ROUTES"]
CUT = {"before": 0, "afterData3": 1, "afterData6": 3, "closed": 4}
TARGET = {3: 8, 6: 1}


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def curve_frequencies(measured_prices):
    """At the measured final stocks each pair of positions defines two future price curves."""
    table = named["run"]()["classes"]
    counts = Counter(), Counter()
    gross = [0, 0]
    for row in table:
        positions = row["price3"], row["price6"]
        assert all(measured_prices[m] == positions for m in row["placements"])
        for arm, column in enumerate(("before", "after")):
            counts[arm][positions] += row[column]
            gross[arm] += row[column] * (positions[1] + 3)
    assert set(counts[0]) == set(counts[1]) and len(counts[0]) == 6
    assert sum(counts[0].values()) == sum(counts[1].values()) == 1536
    assert (counts[0][2, 3], counts[1][2, 3]) == (760, 755)
    assert (counts[0][2, 1], counts[1][2, 1]) == (105, 110)
    assert all(
        counts[0][k] == counts[1][k] for k in counts[0] if k not in ((2, 3), (2, 1))
    )
    assert gross[1] - gross[0] == -10
    ratio = prod(
        Fraction(a**a, counts[1][key] ** counts[1][key]) for key, a in counts[0].items()
    )
    low, high = named["mixed"]["certify"](ratio.numerator, ratio.denominator, 1536)
    assert Fraction(635618823, 10**11) < low < high < Fraction(635618825, 10**11)
    return dict(
        classes=6,
        entropyGainNats=named["source"]["CAPACITY"]["show"]((low, high), 10**11),
        totalFreshGrantsForFourteenthPaymentAt6=gross,
    )


def analyze():
    trials, instrument = load("work.json.gz"), load("receipts.json.gz")
    roster = instrument["roster"]
    gate_counts = {"paid": Counter(), "constant": Counter()}
    examples = {}
    sums = Counter()
    closed = {}
    measured_prices = {}
    for m in range(16):
        row = instrument["cases"][str(m)]
        d = {
            h: next(
                i
                for i, x in enumerate(row["tasks"][str(h)]["contacts"], 1)
                if x[0] == peer
            )
            for h, peer in TARGET.items()
        }
        measured_prices[m] = (d[3], d[6])
        for mode in ("paid", "constant"):
            books = row["modes"][mode]["frames"]
            payers = [named["payments"](frame, roster) for frame in books]
            work = trials[str(m)][mode]
            stages = {}
            for stage, n in CUT.items():
                stages[stage] = {}
                for h, peer in TARGET.items():
                    key = str(h)
                    b = work[stage][key]
                    received = sum(
                        len(x)
                        for traffic in payers[:n]
                        for (u, v), x in traffic.items()
                        if v == h
                    )
                    issued = sum(
                        len(x)
                        for traffic in payers[:n]
                        for (u, v), x in traffic.items()
                        if u == h
                    )
                    funds = sum(12 for i in range(n) if h in PATHS[i // 2])
                    assert (
                        b["begin"] == row["tasks"][key]["start"] + 3 + received + issued
                    )
                    assert b["credit"] == work["before"][key]["credit"] + received
                    paid, restored = b["paid"], b["recharged"]
                    assert len(restored) == 3 and len(paid) >= 1
                    assert b["end"] == b["begin"] + len(paid) + len(restored)
                    assert b["grants"] == {
                        str(b["begin"]): 1,
                        **{str(i): 1 for i in range(b["begin"] + len(paid), b["end"])},
                        str(b["end"]): 2,
                    }
                    s = len(paid) - 1
                    assert s == funds + received - issued
                    order = []
                    for debit, receipt in paid + restored:
                        assert debit & 7 < 3 <= receipt & 7 < 6
                        payee = roster[key]["near"][debit & 7]
                        assert roster[str(payee)]["priority"][(receipt & 7) - 3] == h
                        assert receipt >> 3 == debit >> 3
                        order.append(payee)
                    assert order[:3] == [v for v, *_ in row["tasks"][key]["contacts"]]
                    assert all(v == order[i % 3] for i, v in enumerate(order))
                    assert order.index(peer) + 1 == d[h]
                    stages[stage][h] = s
                    sums["nativePaidContacts"] += len(order)
                    sums["rechargedContacts"] += len(restored)
                    sums["localRefusals"] += 1
                    if stage == "closed":
                        closed.setdefault(h, set()).add((funds, received, issued, s))
            for h, kth, offset in ((3, 7, 2), (6, 14, 3)):
                key = str(h)
                yes = work["held"]["0"][key]
                miss = work["held"]["1"][key]
                assert yes["start"] == miss["start"] == work["closed"][key]["begin"]
                assert yes["budget"] == miss["budget"] + 1 == d[h] + offset
                assert (
                    yes["rescue"] is None
                    and miss["paid"] + [miss["rescue"]] == yes["paid"]
                )
                assert yes["end"] == miss["end"] + 1 == yes["close"] == miss["close"]
                contacts = []
                for issue, receipt in yes["paid"]:
                    assert issue & 7 < 3 <= receipt & 7 < 6
                    peer = roster[key]["near"][issue & 7]
                    assert roster[str(peer)]["priority"][(receipt & 7) - 3] == h
                    assert (issue >> 3) == (receipt >> 3)
                    contacts.append(peer)
                assert (
                    len(contacts) == yes["end"] - yes["start"] == d[h] + 3 * (kth - 1)
                )
                assert contacts[-1] == TARGET[h] and contacts.count(TARGET[h]) == kth
                sums["heldBudgets"] += 2
                sums["heldOneGrantRescues"] += 1
            a, b = d[3], d[6]
            if mode == "constant":
                a = b = 1
            assert stages == {
                "before": {3: 0, 6: 0},
                "afterData3": {3: 12 - 2 * a, 6: 12 - a},
                "afterData6": {3: 16, 6: 32 - 2 * b},
                "closed": {3: 16, 6: 36},
            }
            # Include the one-unit assay mark. The source, detector and target are
            # fixed, and these gates count actual uninterrupted purchases.
            gate_counts[mode]["tenAt3"] += stages["afterData3"][3] + 1 >= 10
            gate_counts[mode]["thirtyAt6"] += stages["afterData6"][6] + 1 >= 30
            if m in (2, 3, 10, 11):
                examples[f"{m}/{mode}"] = [
                    stages["afterData3"][3],
                    stages["afterData6"][6],
                ]
    assert gate_counts == {
        "paid": {"tenAt3": 8, "thirtyAt6": 4},
        "constant": {"tenAt3": 16, "thirtyAt6": 16},
    }
    assert closed == {3: {(24, 4, 12, 16)}, 6: {(48, 12, 24, 36)}}
    assert sums["localRefusals"] == 256 and sums["rechargedContacts"] == 768
    return dict(
        curveFrequencies=curve_frequencies(measured_prices),
        placements=16,
        modes=2,
        surveys=4,
        isolatedWorkers=2,
        **sums,
        gatesByPlacement=gate_counts,
        initiallyPositiveCases=examples,
        finalFundingReceivedSpentAvailable={
            h: list(items)[0] for h, items in closed.items()
        },
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(analyze(), indent=2, sort_keys=True) + "\n"
    file = HERE / "work-summary.json"
    if args.record:
        file.write_text(data)
    assert file.read_text() == data
    print(
        "Verified phase, allowance, two threshold tasks and all bilateral purchases and reporting costs."
    )
