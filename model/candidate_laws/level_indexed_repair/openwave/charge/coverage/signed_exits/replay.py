"""Build the two bounded Level 202 comparisons and the independent Level 0 check."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def values(items):
    return [dict(label=k, value=str(v)) for k, v in items]


def deck():
    report = run_path(str(HERE / "boundary/read.py"))["audit"]()
    response, _, ratio, _, _ = run_path(str(HERE / "polarity/read.py"))["audit"]()
    (a, t), (b, s) = report["arrival"]
    k = next(i for i, x in enumerate(report["doseTests"], 1) if x[2])
    _, _, changes, net, _ = report["doseTests"][k - 1]
    return dict(
        id="signed-boundary",
        title="Which signals keep their sign?",
        rows=["OW-01", "OW-12", "OW-20"],
        preparation="Follow extra work on the settled Level 202 patch. Check a separate potential measurement on the complete Level 0 sphere.",
        scope="Two signed counts are conserved inside the tested boundary. Their interpretation as electric charge and the physical range of a force remain open.",
        frames=[
            dict(
                label="Count crossings in both directions",
                evidence="boundary/README.md",
                substrate="Give 1338 or 1339 one grant. Count every crossing of each of 21 boundaries. On copies, let the outer receivers wait and then spend.",
                observer=f"Observers {a} and {b} each gain one payable task on their respective trials.",
                clock=f"{a} receives on credit {t:,}. {b} receives on its own credit {s:,}.",
                reading="The first group crosses out 13 times and back 12. The other crosses out four times and back three. Each net count predicts one extra task at the correct receiver.",
                values=values(
                    [
                        ("Net crossings on each trial", 1),
                        ("Boundary locations checked", 21),
                        ("Observers at the outer boundary", 126),
                        ("Homes through the boundary", 694),
                    ]
                ),
            ),
            dict(
                label="Let the two releases meet",
                evidence="boundary/README.md",
                substrate="Compare separate and joint launches. First give one grant to each source. Then increase the equal doses at 1338 and 1339.",
                observer=f"At {k} grants each, 247 receives from 298 in the joint trial alone.",
                clock=f"247 identifies that payment on credit {report['jointCredit']:,}.",
                reading="At one grant, the payment changes link the 16 sources in two groups. At five each, returning traffic connects the central pair. Holding the outer receivers removes the difference.",
                values=values(
                    [
                        (
                            "Sizes of the two groups",
                            " and ".join(str(len(g)) for g in report["families"]),
                        ),
                        ("Pairs changing a directed total at one grant", "45 of 120"),
                        ("Changed directed totals at five each", f"{changes:,}"),
                        ("Joint payments less the separate totals", net),
                    ]
                ),
            ),
            dict(
                label="Change sources at fixed receivers",
                evidence="polarity/README.md",
                substrate="On Level 0, admit 6,480 grants at each source separately. Subtract complete turns in the two receiving lanes.",
                observer="Homes 3 and 6 compare the two readings with the source at home 1 and at home 10.",
                clock="Each payer counts complete three-door turns from admission to clearance in its own book.",
                reading="Only home 6 changes sign. With a grounded zero, fixed charges times a positive distance factor would preserve or reverse both signs together. This reciprocal reading fails that test.",
                values=values(
                    [
                        ("Source 1 at 3 / 6", " / ".join(str(x) for x in response[:2])),
                        (
                            "Source 10 at 3 / 6",
                            " / ".join(str(x) for x in response[2:]),
                        ),
                        ("Magnitude cross-ratio against unsigned work", ratio),
                    ]
                ),
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to refresh the deck.")
    path = HERE / "replay.json"
    result = json.dumps(deck(), indent=2) + "\n"
    if sys.argv[1:]:
        path.write_text(result)
    assert path.read_text() == result
    print("Verified both native apertures, their controls and all three frames.")
