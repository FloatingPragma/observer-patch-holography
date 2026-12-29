"""Build the replay from the paid transfers and the two alternative chart readings."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=v) for k, v in values],
        evidence="README.md",
    )


def deck():
    read = run_path(str(HERE / "read.py"))["inspect"]
    based = run_path(str(HERE / "based_read.py"))["audit"]
    a, b = [read(n) for n in (1, 2)]
    x, y = [based(n) for n in (1, 2)]
    assert a["pairs"] == b["pairs"] and a["pair_values"] == b["pair_values"]
    return dict(
        id="screen-sweep-winding",
        rows=["OW-01"],
        title="What does one observer see as a loop sweeps the screen?",
        preparation="Expand a cap on complete Levels 1 and 2, with all intermediate loops in the second survey passing through triangle 0. Two distinct source marks depart through opposite registers.",
        scope="Paid first-return records and derived screen-chart winding. The phase of an independently isolated electric product is still open.",
        frames=[
            frame(
                "Return to the same observer on every contour",
                "Both registers at triangle 0 launch a grant. The guide fixes the next door; ordinary repair then clears.",
                "Observer 0 identifies the launch mark on its first received payment.",
                "The source made one local issue before that first receipt on each opening.",
                "The two native lanes distinguish the parity of the traversed contact count.",
                [
                    ("Level 1 · local / other origin", f"{x['local']} / {x['other']}"),
                    ("Level 2 · local / other origin", f"{y['local']} / {y['other']}"),
                    ("Longest paid loop", str(y["longest"])),
                ],
            ),
            frame(
                "Reverse the path and swap the marks",
                "Repeat both directions with the marks exchanged, then give the two launchers the same mark. Vacating the first two relays stops the signals.",
                "Changing mark names swaps the readings on all enrolled contours. A common mark hides the origin on this detector.",
                "At the two vacant relays the two credits follow the launch, with no return to observer 0.",
                "The measured lane works without an assigned angle on the grant.",
                [
                    ("Tested fixed-source contours", f"{x['loops']} / {y['loops']}"),
                    ("Screen corners covered", f"{a['corners']} / {b['corners']}"),
                ],
            ),
            frame(
                "Compare two possible carried phases",
                "A separate single-launch survey measures the two reciprocal doors. Compare its equal-angle chart against a reciprocal third-turn change along two paths.",
                "Both candidate phases predict every measured lane. Three five-valent corners have opposite inferred signs.",
                "Read the changes in the enrolled cap order. Its index labels preparations, not elapsed time.",
                "An odd and an even winding survive the same native observations.",
                [
                    ("Equal-angle chart", f"{a['total'][0] // 6} turns"),
                    ("Changed comparison", f"{a['total'][1] // 6} turn"),
                    ("Changed corners", ", ".join(map(str, a["changed"]))),
                ],
            ),
            frame(
                "Bring both alternatives into the same lane",
                "Pair the twelve five-valent corners. Surround each pair with its own paid loop.",
                "Each signal returned to its launching lane. A future coherent bypass could compare signs for both directions.",
                "The native qualification uses the first completed lap at its launcher.",
                "The first five predicted real comparisons agree on these two hypotheses. At the sixth, the normalized interference forecasts separate.",
                [
                    ("Number of paid pairs", str(len(a["pairs"]))),
                    ("Last pair", str(tuple(a["pairs"][-1]))),
                    ("Conditional normalized readings", "1/4 or 1"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing replay.")
    target = HERE / "replay.json"
    result = deck()
    if sys.argv[1:] and not target.exists():
        target.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(target.read_text()) == result
    print("Verified the four frames against both independent sweep preparations.")
