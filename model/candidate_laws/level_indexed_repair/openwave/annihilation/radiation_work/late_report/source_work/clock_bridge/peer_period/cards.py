"""Rebuild the peer clock replay from both receivers' archived payments."""
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def build():
    earlier = HERE.parent / "crossed_clocks"
    crossed = run_path(str(earlier / "cards.py"))["build"]()
    assert crossed == json.loads((earlier / "card.json").read_bytes())
    report = run_path(str(HERE / "read.py"))["measure"]()
    assert json.loads(json.dumps(report)) == json.loads((HERE / "periods.json").read_bytes())
    held = {r["receiver"]: r for r in report["cohorts"] if r["group"] == "other openings"}
    def gaps(receiver):
        counts = held[receiver]["arrivalGaps"]
        return ", ".join(str(counts.get(str(n), 0)) for n in (1, 2, 3))
    assay = run_path(str(HERE / "assay.py"))
    data = json.loads(gzip.decompress(assay["ARCHIVE"].read_bytes()))
    arms = assay["check"](data)
    labels = ["free", "one-grant", "two-grants"]
    stamps = ", ".join(str(arms[label][5]) for label in labels)
    return {
        "id": "peer-period",
        "title": "Do three sender ticks give three receiver ticks?",
        "rows": ["OW-02", "OW-03", "OW-26"],
        "preparation": "13 and 26 follow successive payments through the same door within a free release. Their six exchanges on release 36 set the forecast. Compare later grants, other placements and four other openings.",
        "scope": "This measures a recurring landmark on named observers’ clocks. Using it as a constant proper period or the rest frequency of a particular excitation still needs an independent calibration.",
        "frames": [
            crossed,
            {
                "label": "Test the three-tick forecast",
                "substrate": "Enroll all 64 releases at all 16 placements on each of four additional openings. Retain releases with no recurring visits in the exposure counts.",
                "observer": "The sender advances three receipt credits for every enrolled return to the same door. Each receiver measures the gap on its own clock.",
                "clock": "Count successive arrivals from the same partner within one release.",
                "reading": "At both receivers some held intervals differ from three ticks. The return to one sending door fixes no uniform period on the receiving clock.",
                "values": [{"label": "Releases enrolled per direction", "value": str(held[13]["grants"])},
                           {"label": "1-, 2-, 3-tick gaps at 13", "value": gaps(13)},
                           {"label": "1-, 2-, 3-tick gaps at 26", "value": gaps(26)}],
            },
            {
                "label": "Deliver the receiver’s date to observer 0",
                "substrate": "On release 41, replace zero, one or two returning payments to 26 with grants. Keep the two ordinary tickets from 26 to 13.",
                "observer": "13 sends its own date to 0 through a paid relay. 0 receives it on its credit 1937 in all three arms while 26 records three different dates.",
                "clock": "13 and 26 each count their own incoming payments between the chosen door tickets.",
                "reading": "The date delivered to 0 identifies a receiver event on this preparation. It leaves the sender’s elapsed interval unresolved.",
                "values": [{"label": "Sender dates in the three arms", "value": stamps},
                           {"label": "Date from 13 delivered to 0", "value": str(data["arms"]["free"]["at0"][1])}],
            },
            {
                "label": "Price the difference between a grant and stored work",
                "substrate": "On copies of the same release, put two units at 26 before the first issue or supply two grants during the turn. Try one grant with both returns held.",
                "observer": "Measure what 26 can spend on opening and closing copies. Combine those prices with its actual receipts and issues.",
                "clock": "Compare the same numbered tickets. Record the refusal when the second selected ticket fails to appear.",
                "reading": "Stored work and two later grants give the same sender date. The work prices distinguish them. The short control cannot pay for the full turn.",
                "values": [{"label": "Funding inferred for stored and added work", "value": f"{arms['stock'][4]}, {arms['two-grants'][4]}"},
                           {"label": "Second selected ticket on the short arm", "value": str(arms['short'][0])}],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the archived viewer data.")
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if parser.parse_args().write:
        path.write_text(body)
    elif path.read_text() != body:
        raise SystemExit(f"{path.name} differs from the verified evidence.")
