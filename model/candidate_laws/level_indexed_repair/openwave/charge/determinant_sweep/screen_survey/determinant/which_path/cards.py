"""Build the Collider replay from checked counts on both sides of each issued ticket."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    result = run_path(str(HERE / "read.py"))["read"]()
    tours = result[True, "marked", 3]
    bypasses = result[False, "marked", 6]

    def frame(label, preparation, observer, clock, reading, values):
        return dict(label=label, substrate=preparation, observer=observer, clock=clock,
                    reading=reading, values=[dict(label=k, value=str(v)) for k, v in values],
                    evidence="README.md")

    return dict(id="late-tour-report", title="Can a neighbour identify the tour after its return?",
                rows=["OW-01"],
                preparation="On a complete Level 1 sphere, let one grant finish its tour or its shorter bypass. Keep all its books, then ask the neighbour which payer reached it first.",
                scope="Path identification on separately prepared guides. A coherent electric phase comparison remains open.",
                frames=[
                    frame("Obtain a positive receipt on both routes",
                          "Launch at 0 or 1 and let the ordinary flight clear. Pilot 3 or 2 then pays a full three-door turn.",
                          "On each full tour, register 6 or 7 first received from the other register at the launch home. On each bypass its first receipt comes from the pilot.",
                          "The witness reads the payer on its own first credit. Both branches give it a positive receipt.",
                          "One local payer distinguishes all the enrolled tours from the two short bypass standards.",
                          [("Complete tours", tours), ("Bypass standards", bypasses), ("Launch lanes", 2)]),
                    frame("Ask the neighbour to report back",
                          "After clearance, put seven units at the pilot and four at the witness. The witness answers the first pilot request if its first payer was the launch partner, otherwise the second.",
                          "The pilot receives a real payment from the witness after three of its own issues on the tour and six on the bypass. Suppressing the original tag leaves both answers readable.",
                          "The pilot counts its own issues since its local grant. It needs no comparison with the witness's clock.",
                          "Each program pays nine jobs and uses the same eleven extra funding units.",
                          [("Prior issues, tour / bypass", "3 / 6"), ("Tag-free tour answers", result[True, "unmarked", 3]), ("Tag-free bypass answers", result[False, "unmarked", 6])]),
                    frame("Keep the funding and change the answer",
                          "First leave the flight's initial receiving worker vacant. Separately keep the intact flight and have the witness wait for the second request in every arm.",
                          "The stopped flight and the fixed-late protocol both give a payment after six pilot issues. Without the eleven extra units, both stations refuse a first job after clearance.",
                          "All funded trials end with a positive, bilateral answer. A delayed reply has the same funding and job count as an early one.",
                          "These records make path information accessible. Visibility on a common coherent preparation needs its own detector comparison.",
                          [("Stopped tours reporting late", result[True, "stop", 6]), ("Intact tours forced late", result[True, "always_late", 6]), ("New jobs in an unfunded attempt", 0)])])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions. --write regenerates replay.json.")
    replay = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(replay)
    assert dest.read_text() == replay
    print("Verified all three replay frames.")
