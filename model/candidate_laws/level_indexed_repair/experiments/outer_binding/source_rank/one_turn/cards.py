"""Build the viewer frames after checking all four sets of paid books."""

import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read import run  # noqa: E402


def value(label, measured):
    return {"label": label, "value": str(measured)}


def build():
    results = run()
    surveys, control = results[:3], results[3]
    return dict(
        id="one-turn-endpoints",
        rows=["OW-20", "OW-31"],
        title="Can one local turn change twelve detectors?",
        preparation="Fill one vacancy directly or by a payment from observer 0. Use ten donors, twelve stationary receivers, three whole Level 0 openings and the same grants on both arms.",
        scope="The measured response is the redistribution of settled work among fixed collectors. Identifying electric work or a binding spectrum requires a separate calibration.",
        frames=[
            dict(
                label="Give 0 one paid turn",
                substrate="Supply one extra grant to fill the first neighbour directly or through 0. After the setup all working stations have one resident.",
                observer="On opening 2713 detector 15 gains one receipt and 25 loses one on the first unit from donor 0.",
                clock="Each detector counts its own receipts between setup and clearance.",
                reading="A single paid change can move a distant deposit to a different receiver.",
                values=[value("Working donors", 10), value("Receiving stations", 12)],
            ),
            dict(
                label="Change the donor and the dose",
                substrate="Pay each donor successively from one to 64 units, then bring the total to 1,024.",
                observer="The same twelve detectors compare cumulative counts after each clearance. Across preparations the changed pairs span every count difference with zero total.",
                clock="Every exposure closes when all funded work reaches the enrolled collectors.",
                reading="Each individual comparison moves at most one deposit. Several independent response patterns can come from one changed door.",
                values=[
                    value("Comparisons", sum(s["comparisons"] for s in surveys)),
                    value("Nonzero differences", sum(s["counts"][1] for s in surveys)),
                    value("Rank on the held opening", surveys[-1]["rank"]),
                ],
            ),
            dict(
                label="Correct one turn, then test two",
                substrate="Follow the 1,024-unit exposure with one corrective grant on each arm and then the same fresh probe. A separate control prepares two source turns.",
                observer="On the held opening the corrective grants from 0 and 5 restore equal totals before donor 3 reaches detector 9 on both arms. The two-turn control moves two deposits in four grants.",
                clock="The fresh probe follows the two separately dated corrections.",
                reading="Two relocations exclude a single changed door under these shutter and funding conditions.",
                values=[
                    value(
                        "Matched fresh challenges", sum(s["trials"] for s in surveys)
                    ),
                    value("Relocations in control", max(control["counts"])),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions; --write refreshes the replay.")
    raw = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(raw)
    assert dest.read_text() == raw
