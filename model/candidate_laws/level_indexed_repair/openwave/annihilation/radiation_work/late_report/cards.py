"""Build the observer's late-report replay from the reconstructed payments."""

from pathlib import Path
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))


def deck():
    observations = reader["check"]()
    schedules = reader["THREE"]

    def values(label, values):
        return {"label": label, "value": ", ".join(str(v) for v in values)}

    def reports(marks, timings):
        return [observations["held", 2, marks, timing] for timing in timings]

    science = reports("distinct", schedules)
    reversed_launch = reports("distinct", ("A-intake", "A-cleared"))
    at_payer = reports("at-payer", schedules)
    local_card = runpy.run_path(str(HERE / "substitute/read.py"))["check"]()
    assert local_card == json.loads((HERE / "substitute/card.json").read_text())
    grants = runpy.run_path(str(HERE / "source_work/read.py"))["check"]()
    return {
        "id": "late-source-report",
        "title": "What did a late observer hear?",
        "rows": ["OW-08"],
        "preparation": "At opening 2 on the changed analyzer, fund sources A and B. Once both units have been absorbed, give 1281 three fresh units. One payment goes to the previously silent 7296.",
        "scope": "The native report identifies a source schedule on a calibrated menu. The order of the launches and the positions of the marks affect what the listener can infer.",
        "frames": [
            {
                "label": "Open the listener’s first record",
                "substrate": "Observer 1281 makes a full paid turn after collection. Each of its three neighbours receives one payment.",
                "observer": "7296 receives its first ticket from 1281 in all three source preparations.",
                "clock": "The three alternatives are timed by local mixer and collection events.",
                "reading": "The direction and combined payload agree. The retained page supplies the independently dated source record.",
                "values": [
                    values(
                        "Earlier entries at 7296", [x["priorEntries"] for x in science]
                    ),
                    values("Incoming words", [x["queryWord"] for x in science]),
                ],
            },
            {
                "label": "Read the author’s date",
                "substrate": "The original travels from 1666 through 1671 and 1664 to the reporting payer.",
                "observer": "The listener reads the author and credit when the original first entered that author’s book.",
                "clock": "1666 dates the source record. 7296 receives the copy on its own credit 1.",
                "reading": "The three dates identify joint release, A after B’s first mixer intake, or A after B’s absorption on this opening.",
                "values": [
                    values("Author 1666’s credits", [x["page"][1] for x in science]),
                    values("Relay chain", [step[0] for step in science[0]["path"]]),
                ],
            },
            {
                "label": "Reverse the first launch",
                "substrate": "Release A first. Fund B on the first mixer intake or after A clears. Independently move the third label from 1671 to 1281 on the original schedules.",
                "observer": "7296 reads an identical first page in both A-first cases and the joint launch. Moving the third mark preserves the three payloads but changes the author.",
                "clock": "All these reports arrive on the listener’s credit 1.",
                "reading": "The dates distinguish three specified preparations. A single page cannot establish that two source units met.",
                "values": [
                    values(
                        "1666 dates after reversing launch",
                        [x["page"][1] for x in reversed_launch],
                    ),
                    values(
                        "Authors with the mark at 1281",
                        [x["page"][0] for x in at_payer],
                    ),
                ],
            },
            local_card,
            {
                "label": "Measure the four source budgets",
                "substrate": "At each source use matched copies at both ends of the science interval. One pilot receipt funds two opportunities to pay. A second receipt closes the window.",
                "observer": "1679, 1689, 1285 and 1666 each count one issue in the basic assay and two with an extra grant.",
                "clock": "Each site counts issues between two pilot receipts on its own clock. All science payments come from the original unprobed release.",
                "reading": "With one measured resident at both endpoints each observer’s issues minus receipts gives its external grants. The four sources distinguish the two histories that 7296 alone cannot separate.",
                "values": [
                    values("Grants in the original", grants["together"]),
                    values("Grants in the replacement", grants["primed"]),
                ],
                "evidence": "source_work/README.md",
            },
        ],
    }


if __name__ == "__main__":
    text = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            stream.write(text)
    assert path.read_text() == text
    print(
        "Five late-observer frames verified, including replacements and measured grants."
    )
