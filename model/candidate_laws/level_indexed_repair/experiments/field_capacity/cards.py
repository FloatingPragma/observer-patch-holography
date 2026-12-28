"""Build the Collider replay from the two native field-capacity records."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def frame(label, preparation, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=preparation,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(runs):
    original, repeat = runs
    gate = original["gate"]
    pairs = [r for r in original["subsetArms"] if r["maxHeld"] == 2]
    assert gate == 2 and [r["sources"] for r in pairs] == [[1, 7], [1, 13], [7, 13]]
    frames = [
        frame(
            "Choose two incoming doors",
            "The Level 0 seed-1777 opening is fully settled. Three neighbours are ready to pay station 2.",
            "Station 2",
            f"Opening credit {original['startingGateCredit']}, entry {original['startingGateEntry']}",
            "The gate starts with no surplus. Each selected neighbour receives one grant. Station 2 receives none.",
            [
                ("Eligible neighbours", ", ".join(map(str, original["neighbours"]))),
                ("Blank arm", "No payments through clearance"),
            ],
        )
    ]
    for r in pairs:
        left, right = r["twoEndReceipts"]
        a, b = r["fullOutput"]
        assert (
            a["marks"] == b["marks"] == [99, 98]
            and r["fullOutput"] == pairs[0]["fullOutput"]
        )
        assert a["ticket"] == [2, 2, 33] and b["ticket"] == [2, 0, 33]
        source_names = " and ".join(map(str, r["sources"]))
        frames.append(
            frame(
                f"Open the grants at {source_names}",
                f"One unit is released at each of {source_names}. Station 2 receives both before paying.",
                "Gate 2 and payees 1 and 7",
                f"Gate credits {r['input'][0]['credit']} and {r['input'][1]['credit']}. Payee credits {left['credit']} and {right['credit']}.",
                "Gate 2 sends identical tickets, masks, original pages and clock reports across the three pair preparations. Each payee reads its own receipt entry.",
                [
                    ("First payout", "to 1 · door 2 · ordinal 33"),
                    ("Second payout", "to 7 · door 0 · ordinal 33"),
                    ("Station 1 entry", left["entry"]),
                    ("Station 7 entry", right["entry"]),
                ],
            )
        )
    (triple,) = [r for r in original["subsetArms"] if r["maxHeld"] == 3]
    assert triple["twoEndReceipts"][:2] == pairs[0]["twoEndReceipts"]
    frames.append(
        frame(
            "Let the third donor participate",
            "Open one grant each at stations 1, 7 and 13.",
            "Station 2",
            f"Gate credits {triple['input'][0]['credit']}–{triple['input'][-1]['credit']}",
            "Gate 2 records all three arrivals before any debit. The first two payees see the same entries as in the 1-and-7 trial. Their pair decoder required a known dose of two.",
            [
                ("Available units", triple["maxHeld"]),
                ("Third payout", str(tuple(triple["fullOutput"][2]["ticket"]))),
            ],
        )
    )
    duplicate = next(
        r for r in original["repeatedSourceControls"] if r["sources"] == [1, 1]
    )
    gap = duplicate["repeatedContact"]
    frames.append(
        frame(
            "Fund the same donor twice",
            "Station 1 receives both grants. Its first payment goes to station 2.",
            "Station 2",
            f"Gate credits {gap['first']['credit']} and {gap['next']['credit']}",
            "The same door delivers twice. Station 2 makes a payment between those two receipts and has only one new unit before its first payout.",
            [
                ("Intervening debit entry", gap["paidBetween"]["entry"]),
                ("First occupied balance", duplicate["maxHeld"]),
            ],
        )
    )
    other_pairs = [r for r in repeat["subsetArms"] if r["maxHeld"] == 2]
    marks = {tuple(r["sources"]): r["fullOutput"][0]["marks"] for r in other_pairs}
    assert repeat["gate"] == 28 and marks == {
        (15, 31): [99, 97],
        (15, 35): [98, 97],
        (31, 35): [99, 97],
    }
    frames.append(
        frame(
            "Repeat on a second opening",
            "The same selection rule on seed 1901 chooses station 28 and neighbours 15, 31 and 35.",
            "Station 28 and payees 15 and 35",
            f"Gate payout credit {other_pairs[0]['fullOutput'][0]['credit']}",
            "The payees still distinguish the three input pairs. This gate also transmits a different clock report when 31 is absent.",
            [
                ("Reports with 31 participating", "99, 97"),
                ("Reports with 15 and 35", "98, 97"),
            ],
        )
    )
    return dict(
        id="field-capacity",
        title="Which two incoming units can the payees distinguish?",
        rows=["OW-04", "OW-07"],
        preparation="Two fully settled Level 0 banks, all eight subsets of three donors, and doubled or tripled grants at single donors.",
        scope="The records establish local occupation and multiple distinguishable input configurations. A representation with one pure outgoing mode per pair reading needs residual memory on seed 1777. Individual identity after mixing, quantum statistics and the exchange phase remain open.",
        frames=frames,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = (
        json.dumps(
            replay(json.loads((HERE / "records.json").read_text())),
            indent=2,
            ensure_ascii=False,
        )
        + "\n"
    )
    target = HERE / "replay.json"
    if args.write:
        target.write_text(out)
    else:
        assert target.read_text() == out
