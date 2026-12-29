"""Generate the three public comparisons from paired native flights."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def v(label, value):
    return dict(label=label, value=str(value))


def build():
    n, example, odds = run_path(str(HERE / "read.py"))["evaluate"]()
    _, _, first, last = example["first discount"]
    return dict(
        id="central-source-approach",
        title="When can a central source change the path of a probe?",
        rows=["OW-31"],
        preparation="Release one grant from every working home two to four contacts from observer 389, except the catcher at 83. Repeat on four openings of the complete Level 2 sphere.",
        scope="This compares paid directions and actual work at a catcher. Contact counts give the tested shells. A hydrogen-like binding energy and spatial modes of a freely bound pair remain open.",
        frames=[
            dict(
                label="Follow the approach",
                substrate="Compare an empty centre with the same centre holding one quiet grant. Release the probe with every working door open.",
                observer="Each payer and working payee identify the next step. Classify its direction by the number of surveyed contacts to 389.",
                clock="The approach ends at the first receipt at 389 or at collection elsewhere.",
                reading="Every approach is identical on the two preparations, including the first inward or outward step.",
                values=[
                    v("Probe launches", n["starts"]),
                    v("Matched approach transfers", n["quiet prefix tickets"]),
                    v("Quiet / dark inward odds", "1 on all three shells"),
                ],
            ),
            dict(
                label="Fund the centre only when the probe arrives",
                substrate="Start with 389 empty. If it receives the probe, give it one grant at that receipt and allow the flight to continue.",
                observer="On opening 1477 the probe from 148 reaches 389 from 138. Its next payment goes to 412. At 83, the first job paying 92 then costs one grant instead of two.",
                clock="Observer 389 first records the incoming probe. Observer 83’s first science receipt precedes its paid job.",
                reading="The delayed grant copies the entire probe route and the final job price on every trial. The work saving can be produced at first contact.",
                values=[
                    v("Centre and catcher, transfer numbers", f"{first} / {last}"),
                    v("Central encounters", n["reach"]),
                    v("Discounts after an encounter", n["from centre to catcher"]),
                ],
            ),
            dict(
                label="Let the centre emit first",
                substrate="Give 389 two grants and allow one pulse to clear. Then launch each probe. The earlier issues of the pulse change which doors are ready.",
                observer="Probe 153 turns inward and 397 turns outward at the same initial distance on opening 1477. The earlier pulse tickets forecast the first altered payee.",
                clock="Each forecast uses pulse issues recorded before the probe grant.",
                reading="A paid central disturbance changes observable directions. Its earlier route explains both senses of the deflection.",
                values=[
                    v(
                        "Changed approaches predicted",
                        n["predicted changed approaches"],
                    ),
                    v(
                        "First steps changed inward / outward",
                        f"{n['more inward']} / {n['more outward']}",
                    ),
                    v(
                        "Inward odds ratios by shell",
                        ", ".join(str(t[2]) for t in odds.values()),
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions; --write refreshes the replay.")
    raw = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(raw)
    assert dest.read_text() == raw
