"""Read station 0's actual entry and credit on the first decisive binary booking."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "three_source"))
from acquire import cold_bank, settle, read_exposure, readers
from held import PLANS


def run():
    reading = json.loads((HERE / "bulk-readings.json").read_bytes())["dose178"][0]
    seen = []
    for case in reading["example"]["localReadings"]:
        seed, i, j = case["tag"]
        start = settle(cold_bank(seed), {0: i, 1: j})
        bank = settle(start, {0: 178})
        first = int(start.credit[0] + start.debit[0])
        limit = reading["shortestFixedLocalPrefix"]
        words = bank.words(0)[first : first + limit]
        bits = bytes(int((v & 7) >= 3) for v in words)
        assert bits[:-1].hex() == reading["example"]["commonPrefix"]
        journal = iter(bank.journal(0))
        event = next(e for e in journal if e["version"] == first + limit)
        assert event["kind"] == ("credit" if bits[-1] else "debit")
        assert event["clock"]["credit"] == int(start.credit[0]) + sum(bits)
        actual = [
            read_exposure(bank, settle(bank, plan), *readers(bank))[0] for plan in PLANS
        ]
        assert case["measured"] == actual
        seen.append(
            dict(
                preparation=case["tag"],
                sourceOpeningCredit=int(start.credit[0]),
                openingLocalEntry=first,
                incomingInFirst154=sum(bits[:-1]),
                signedLocalReading=event,
                sourceCreditBeforeDecisive=int(start.credit[0]) + sum(bits[:-1]),
                actualHeld=actual,
            )
        )
    return seen


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    path = HERE / "bulk-witness.json"
    if args.write:
        path.write_text(result)
    else:
        assert path.read_text() == result
    print(result)
