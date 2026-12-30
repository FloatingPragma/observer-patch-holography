"""Build the three live frames from the independently checked receipt comparisons."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def deck():
    result = run_path(str(HERE / "read.py"))["verify"]()
    joint, local = result["joint"], result["atN"]
    assert joint["X"] == joint["N"]
    assert local["sourceOff"] == local["vacant"]
    def values(**counts):
        return [{"label": name, "value": str(v)} for name, v in counts.items()]

    frames = [
        dict(label="Buy the same job after either catch",
             substrate="One grant at 1940 ends with D paying X or N. Both catchers started vacant. The route to D is the same.",
             observer="After N catches, pay D to fill X. After X catches, pay N to fill it. W then hears the same two payers, pays 32674305, and the same two outlets sign restoration.",
             clock="W hears 32674307 first and its closing payer second. All costs here start after the catch and include restoration.",
             reading="Either actual catch saves one grant on the same job. The adopted 511 keV work unit carries over to N as well as X.",
             values=values(Blank=joint["blank"], X=joint["X"], N=joint["N"])),
        dict(label="Ask the alternative catcher to pay",
             substrate="Use a fresh continuation of the N arrival, before matching X. Fund N's next payment and one fixed sequence of work and restoration grants.",
             observer="N pays 32676868, who pays 32674307. W then hears 32674307 and sends the job to its payee. The source-off control needs one more grant.",
             clock="Below the bid, W sees only its closing payer within this test. Above threshold, the closing payment is W’s second receipt.",
             reading="N's direct local purchase accounts for its one-grant saving. A local deposit at N attains the same threshold as the long optical flight.",
             values=values(Caught=local["capture"], Vacant=local["vacant"], Direct=local["direct"])),
        dict(label="Test whether zero is forced",
             substrate="Count all nine exterior recipients on the earlier restored 822-grant surveys. Keep the signed readings from six sources fixed, including X at −3.",
             observer="Optical observer T receives and returns one payment. Its retained signed change, if independently measured, equals one plus N’s signed reading.",
             clock="T’s first incoming payment and next payout locate the comparison on its own book. Both signed instruments can read the same records.",
             reading="A change of gains preserves every original coefficient modulo three and lets N read +3 against X at −3. Independent electrical and inertial measurements remain open.",
             values=values(**{"Exterior stations": result["outlets"],
                              "First N reading": result["alternativeN"][0],
                              "Other N reading": f"+{result['alternativeN'][2]}"})),
    ]
    for frame in frames:
        frame["evidence"] = "README.md"
    return dict(id="two-optical-catches", title="What can the other optical catch pay?",
                rows=["OW-02", "OW-09"],
                preparation="On a bounded Level 202 patch, one free optical flight ends at X or N. W measures the work it can buy after it stops.",
                scope="Both catches supply the same calibrated work. A separate test follows which signed readings can be assigned to N on the same records.",
                frames=frames)


if __name__ == "__main__":
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(raw)
    assert __debug__ and sys.argv[1:] in ([], ["--write"]) and path.read_text() == raw
    print("two-optical-catches: three verified frames")
