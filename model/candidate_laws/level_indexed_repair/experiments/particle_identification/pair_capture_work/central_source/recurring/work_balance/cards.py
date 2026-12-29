"""Build the continuing-source replay from the native work counts and the checked chart."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def value(label, n):
    return dict(label=label, value=str(n))


def build():
    rows, bound = run_path(str(HERE / "limit.py"))["verify"]()

    def pair(n):
        return " / ".join(map(str, rows[n]["at148"]))

    return dict(
        id="continuing-source-work-balance",
        rows=["OW-31"],
        title="Does the three-receipt gain persist?",
        preparation="From the same two-probe opening, fund a source turn at 389 on one arm and the matched 25-contact preparation on the other. Release up to 512 free probes from 153.",
        scope="The measured quantities are arriving payments and the later jobs they finance. Spectroscopic binding requires an energy and phase measurement on the same source.",
        frames=[
            dict(
                label="Repeat the same free probe",
                substrate="Use the continuing working doors. Let every release clear before admitting the next unit.",
                observer="Observer 148 dates each arrival since the opening. A three-receipt increase on the first probe disappears from the cumulative count by the eighth.",
                clock="Count local receipts through each cleared exposure; no elapsed-time conversion is used.",
                reading="Copying the first gain to every later probe fails.",
                values=[
                    value("One probe · bypass / turned", pair(1)),
                    value("Eight probes", pair(8)),
                ],
            ),
            dict(
                label="Account for every excess visit",
                substrate="On copies of each science cut, buy one correction at 389 on the bypass bank and one at 390 on the turned bank.",
                observer="The difference between these two routes, with the initial source issue accounted for, gives the earlier differences at every local paying and receiving door.",
                clock="The two corrections are measured after the science exposure. A new held probe from 148 then takes the same route on both arms.",
                reading="The changed door can produce a long free journey while altering cumulative traffic by a bounded amount.",
                values=[
                    value("Local bins at each cut", 3828),
                    value(
                        "Change in total payments at one probe",
                        rows[1]["science"][1] - rows[1]["science"][0],
                    ),
                    value(
                        "Change at 512 probes",
                        rows[512]["science"][1] - rows[512]["science"][0],
                    ),
                ],
            ),
            dict(
                label="Bound the cumulative reading before release",
                substrate="Check the reciprocal contacts and the shortest path from observer 148 to an absorbing door.",
                observer="Both corrective visits are bounded by three departures per contact layer. Their difference bounds what 148 can count in the science series.",
                clock="The ceiling applies to any total dose counted from the same matched opening.",
                reading="A fixed gain of three receipts per probe would exceed the ceiling by probe eight. At 512 the measured counts agree exactly.",
                values=[
                    value("Contacts to absorption", 7),
                    value("Maximum cumulative difference", bound),
                    value("512 probes · bypass / turned", pair(512)),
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
