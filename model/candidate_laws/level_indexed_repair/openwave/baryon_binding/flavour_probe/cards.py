"""Verify the LDC replay against the frozen books and the common reader."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def values(items):
    return [dict(label=label, value=str(value)) for label, value in items]


def replay(r):
    capture = r["localCapture"]["16"]
    assert capture == r["localCapture"]["8"]
    first, second = (v if v < 3 else v - 5 for v in capture)
    left, right = r["outletSigned"]
    work = r["workAt5"]
    pay = r["ordinaryPayers"]
    path = r["matchedPath"]
    return dict(
        id="flavour-current",
        rows=["OW-12", "OW-13"],
        title="Does the second source reading arrive?",
        preparation="On the whole Level 0 release bank, fund 16 or 8. Both pay 5. Read each station’s spendable tasks and first paid door on fresh copies.",
        scope="Two supplied choices of meter distinguish ten small source mixtures. A paid guide control locates their signed distinction at the donors after a matched flight. Electric and flavour interactions on a common target remain open.",
        frames=[
            dict(
                label="Read the ten mixtures before release",
                substrate="Hold exactly three grants at 0, 16 and 8. Test every distribution on both intake priorities.",
                observer="Each of 38 observers buys tasks to first refusal, then purchases one more. Pool copies to read each holding and ready door.",
                clock="At each station count its own ordered payments, refusal and next purchase.",
                reading="Two differently calibrated five-valued meters identify every mixture. Even all of the calibrated ternary readings together merge several mixtures.",
                values=values(
                    [
                        ("Joint ternary classes", r["ternaryClasses"]),
                        ("Two five-valued meters’ classes", r["fiveClasses"]),
                        ("Five-valued meters available", r["fiveChoices"]),
                    ]
                ),
            ),
            dict(
                label="Buy work at the common receiver",
                substrate="Give 16 or 8 one grant and allow it to pay 5. Put another two grants at 5 or park those two at 4.",
                observer="5 records its payer and buys all affordable tasks. Neighbours 16 and 8 record opposite second-current increments on a full turn.",
                clock="Read 5’s first receipt, each subsequent debit, and the first refusal in each arm.",
                reading="Opposite source signs produce an identical local increment at 5. The direction of the outgoing payment fixes its second-current increment under either preparation.",
                values=values(
                    [
                        ("Local meter pair at 5", f"{first}, {second}"),
                        (
                            "Tasks with two grants at 5 or at 4",
                            f"{work['load']}, {work['park']}",
                        ),
                        (
                            "Second-current increments at 16 and 8",
                            f"+{left}, {right - 5}",
                        ),
                    ]
                ),
            ),
            dict(
                label="Match the flight and query the source",
                substrate="Prime the control opening with actual payments 0 → 5 → 8. Now fund 16 or 8, receive at 5, and let all stations evolve freely.",
                observer="4 records the last payer. On a fresh copy after arrival, 16 buys one further task and records which neighbour it pays.",
                clock="Follow each station’s local debits and credits through 4’s first receipt. Then read the independent, separately funded source query.",
                reading="The fresh free-flight books match at every station. A single additional payment from 16 still separates the source preparations.",
                values=values(
                    [
                        (
                            "Ordinary last payers for 16 and 8",
                            f"{pay['16'][0]}, {pay['8'][0]}",
                        ),
                        ("Matched free flight", " → ".join(map(str, path))),
                        (
                            "Postflight payee at 16, for sources 16 and 8",
                            ", ".join(map(str, r["paidSourceQuery"]["16"])),
                        ),
                    ]
                ),
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    readings = runpy.run_path(str(HERE / "read.py"))["analyze"]()
    assert readings == json.loads((HERE / "readings.json").read_text())
    frozen = json.dumps(replay(readings), indent=2, ensure_ascii=False) + "\n"
    dest = HERE / "replay.json"
    if parser.parse_args().record:
        with dest.open("x") as f:
            f.write(frozen)
    assert dest.read_text() == frozen
    print("Verified three replay frames on both native receipt panels.")
