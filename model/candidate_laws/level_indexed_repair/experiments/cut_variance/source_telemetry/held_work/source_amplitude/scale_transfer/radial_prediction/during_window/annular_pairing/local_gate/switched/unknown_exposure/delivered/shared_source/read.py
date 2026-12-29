"""Compare the local work paid on a report contact with the modular score of 43's word."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import takewhile
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from cases import cases, reader  # noqa: E402

ARMS = ("baseline", "core", "annulus", "both")
REFERENCE = (Fraction(3, 8), Fraction(1, 8), Fraction(1, 8), Fraction(3, 8))


def first_payments(start, words, payer, payee):
    """Read the first block at the payee's local funding mark; verify all tickets."""
    door = start[payer]["near"].index(payee)
    incoming = 3 + start[payee]["priority"].index(payer)
    sent = [w >> 3 for w in words[payer] if w & 7 == door]
    entry = words[payee]
    initial = list(takewhile(lambda w: w & 7 == incoming, entry))
    assert initial and len(initial) < len(entry)
    assert all(w & 7 != incoming for w in entry[len(initial) :])
    assert [w >> 3 for w in initial] == sent
    early_credit = start[payee]["credit"]
    first_ticket = start[payer]["sent"][door] + 1
    return {
        "count": len(initial),
        "payeeCredits": [early_credit + 1, early_credit + len(initial)],
        "payerDoor": door,
        "ordinals": [first_ticket, first_ticket + len(initial) - 1],
        "closingSlot": entry[len(initial)] & 7,
    }


def measure():
    archive = reader["load"](HERE.parent / "reports.json.gz")
    out = {}
    for key, _, _, _, _, opening, raw in cases():
        seed, mask, arm = key.split("/")
        if seed not in ("1500", "1504") or arm not in ARMS:
            continue
        early = reader["book"](raw["early"])
        start = reader["after_source"](opening, early)
        report = archive[key]["before"]
        words = reader["book"](report["words"])
        at43 = words[43]
        opened, closed = report["receiverCredits"]
        assert start[43]["credit"] == opened and closed - opened == len(at43)
        assert all((entry & 7) >= 3 for entry in at43)
        paid = report["work"]["paid"]
        assert paid == 23 + len(at43)
        n64 = sum(start[43]["priority"][(entry & 7) - 3] == 64 for entry in at43)
        out[int(seed), int(mask), arm] = dict(
            word=at43,
            paymentsTo4=first_payments(start, words, 1, 4),
            paymentsTo13=first_payments(start, words, 4, 13),
            at43From64=n64,
            frame=[opened, closed],
            paid=paid,
            redemption=report["work"],
            probe=report["probe43"],
            issues=sum((w & 7) < 3 for tape in words.values() for w in tape),
        )
    assert len(out) == 128
    return out


def basic(out, arm):
    rows = [out[1500, mask, arm] for mask in range(16)]
    counts = Counter(row["word"] for row in rows)
    classes = sorted(counts.values())
    least = min(classes)
    rare = [i for i, r in enumerate(rows) if counts[r["word"]] == least]
    work = [r["paymentsTo4"]["count"] - 182 for r in rows]
    assert set(work) == {0, 1}
    errors = [i for i, k in enumerate(work) if bool(k) != (i in rare)]
    return {
        "reportClassSizes": classes,
        "dateAndReportClassSizes": sorted(
            Counter((tuple(r["frame"]), r["word"]) for r in rows).values()
        ),
        "rarePlacements": rare,
        "workMismatchPlacements": errors,
        "receiverWorkPrices": sorted(set(r["paid"] for r in rows)),
        "sampleReceivingBooks": [rows[i]["paymentsTo4"] for i in (0, 2)],
    }


def factorial(out):
    data = [out[1504, 5, arm] for arm in ARMS]
    n = [r["paymentsTo13"]["count"] for r in data]
    assert n == [40, 39, 41, 40]
    assert [len(r["word"]) for r in data] == [526, 526, 530, 530]
    assert [r["at43From64"] for r in data] == [53, 54, 54, 55]
    assert len({r["word"] for r in data}) == 4
    for i, j in [(0, 1), (2, 3)]:
        for key in ("frame", "redemption", "probe", "issues"):
            assert data[i][key] == data[j][key]
    assert [r["issues"] for r in data] == [17952, 17952, 18012, 18012]
    for prior, reading in zip(REFERENCE, n, strict=True):
        # exp(-K) = (3/8) * exp(-ln(3) * abs(n-40)) on every measured outcome.
        assert prior == Fraction(3, 8) / 3 ** abs(reading - 40)

    held = [out[1500, 5, arm] for arm in ARMS]
    assert [r["paymentsTo13"]["count"] for r in held] == [40] * 4
    assert len({r["word"] for r in held}) == 4
    return {
        "receiptsFrom4": [r["paymentsTo13"] for r in data],
        "receiverFrameAt43": [r["frame"] for r in data],
        "receiverPaid": [r["paid"] for r in data],
        "totalReportPayments": [r["issues"] for r in data],
        "receiverReceiptsFrom64": [r["at43From64"] for r in data],
        "otherOpeningCounts": [r["paymentsTo13"]["count"] for r in held],
    }


def compare():
    out = measure()
    table = {a: basic(out, a) for a in ARMS}
    for a in ("baseline", "annulus"):
        r = table[a]
        assert r["reportClassSizes"] == [4, 12]
        assert r["rarePlacements"] == [0, 1, 4, 5] and not r["workMismatchPlacements"]
        for mask in range(16):
            row = out[1500, mask, a]
            probability = Fraction(4 if mask in r["rarePlacements"] else 12, 16)
            # The exact reference probability implied by the independently read work.
            assert probability == Fraction(3, 4) / 3 ** (
                row["paymentsTo4"]["count"] - 182
            )
    assert table["baseline"]["receiverWorkPrices"] == [549]
    assert table["annulus"]["receiverWorkPrices"] == [550]
    assert table["baseline"]["dateAndReportClassSizes"] == [4, 4, 8]
    assert table["annulus"]["dateAndReportClassSizes"] == [4, 4, 4, 4]
    assert table["core"]["reportClassSizes"] == [1] * 4 + [3] * 4
    assert len(table["core"]["workMismatchPlacements"]) == 6
    return {"ordinary1500": table, "fourSettings1504Placement5": factorial(out)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = compare()
    serialized = json.dumps(result, sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(serialized)
    assert serialized == path.read_text()
    print(
        "Verified 128 native frames, the 12:4 multiplicities, both clocked work contacts and transfer controls."
    )
