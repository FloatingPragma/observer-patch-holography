"""Verify the public replay against the native work and clock records."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
data = run_path(str(HERE / "read.py"))["check"]()
arms = data["arms"]


def frame(label, setup, observer, clock, reading, values):
    return {
        "label": label,
        "substrate": setup,
        "observer": observer,
        "clock": clock,
        "reading": reading,
        "values": [{"label": k, "value": v} for k, v in values],
        "evidence": "README.md",
    }


def dates(values):
    return ", ".join(map(str, values))


deck = {
    "id": "two-return-clocks",
    "title": "Can two observers read regular returns from the same release?",
    "rows": ["OW-03", "OW-31"],
    "preparation": "One freely released unit passes two reporting clocks. Price the opening jobs on separate copies, then hear the dates the two observers send each other.",
    "scope": "Each observer counts local receipts. The period bound concerns a common dating of the events. Physical clock rates, a binding interaction and an optical carrier phase remain open.",
    "frames": [
        frame(
            "Read both dates on one flight",
            "One grant at 1357 releases the unit. The two clocks receive ordinary payments with no later funding.",
            "1712 receives three of its own visits between 1719’s first and second dates. Its own next interval then encloses two of 1719’s intervals.",
            "Each observer counts 1 to 4 locally. In any one common increasing dating, at least one has a longest interval more than twice its shortest. Their physical clock rates may vary.",
            "The intervals overlap in opposite orders within a single undriven flight.",
            [
                ("1712 hears", dates(arms["0/A"][1712])),
                ("1719 hears", dates(arms["0/A"][1719])),
            ],
        ),
        frame(
            "Move the long interval to the other pair",
            "The cost of paying 1714 from the unopened source changes from one grant to three. All other sellers keep their initial prices.",
            "The opening job menus predict the released unit’s entire route. This time 1353 and 1358 receive the crossed dates.",
            "Both clock pairs recorded their own local receipts. The prediction used the prices before release.",
            "Initial directional work on this guide forecasts which observers record the crossed intervals.",
            [
                ("1353 hears", dates(arms["1/A"][1353])),
                ("1358 hears", dates(arms["1/A"][1358])),
                ("Sellers", str(data["sellers"])),
            ],
        ),
        frame(
            "Look for work that the two clocks miss",
            "On this second mounting, release 1357 alone or release it together with 1358. Both units run freely.",
            "1712 and 1719 have identical complete journals on the two shots. A separate buyer at 1674 pays less for the same first transfer to 1679 after the double release.",
            "The endpoints identify the same paid job by both ordinals. The separate clock at 1353 also distinguishes the pair.",
            "A further spendable deposit can accompany the same two clock journals.",
            [
                ("1357 alone", f"{data['prices'][1]} grants"),
                ("Both sources", f"{data['prices'][3]} grant"),
                ("1353 hears on pair", dates(arms["1/AB"][1353])),
            ],
        ),
    ],
}
raw = (json.dumps(deck, ensure_ascii=False, indent=2) + "\n").encode()
if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
    raise SystemExit("Use assertions. --write creates the export.")
if sys.argv[1:]:
    (HERE / "replay.json").write_bytes(raw)
assert (HERE / "replay.json").read_bytes() == raw
