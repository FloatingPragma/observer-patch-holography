"""Build the two-register count replay directly from the released books."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def deck():
    frame = run_path(str(HERE.parent / "cards.py"))["frame"]
    inspect = run_path(str(HERE / "read.py"))["inspect"]
    a, b = (inspect(n) for n in (1, 2))
    return dict(
        id="two-register-pair-count",
        rows=["OW-01"],
        title="What do two counters see after one lap?",
        preparation="One unmarked grant can leave each register at home 0. Both outputs wait for a paid closing receipt.",
        scope="Native number counts and a controlled test of a proposed two-mode analyzer. Antisymmetry and electric phase still require separate measurements.",
        frames=[
            frame(
                "Count at both returning registers",
                "Start both sources or one source on the same mounted contour. Hold the returns after one lap.",
                "Both observers read one science receipt before their own closing payment for every paired release.",
                "Their closing credits are both 2 on a pair and both 1 on a blank.",
                "The two source paths have disjoint intermediate working registers.",
                [
                    ("Level 1 / Level 2 contours", f"{a[0]} / {b[0]}"),
                    ("Lane-exchanging contours", str(a[1] + b[1])),
                ],
            ),
            frame(
                "Check that a double is visible",
                "Fund two complete turns at only one last payer. On another copy leave the first relay from source 0 vacant.",
                "The two-grant standard gives either receiver a resolvable double. The vacancy removes exactly the share from source 0.",
                "The receiver of two standards gets its closing payment on credit 3.",
                "The same counters distinguish a split, a double and a loss.",
                [
                    ("Two calibration arms", "(2, 0) / (0, 2)"),
                    ("Controlled preparations", str(7 * (a[0] + b[0]))),
                ],
            ),
            frame(
                "Test the apparent balanced analyzer",
                "Mix two measured routing settings equally, one that exchanges the lanes and one that preserves them.",
                "Either single appears at each port half the time. The pair is split every time. Each routing setting already predicts that result.",
                "Compare the same closing window on every enrolled copy.",
                "To qualify the pair as a determinant probe, repeat the count in an independently calibrated mixing basis and compare the pair phase with a bypass.",
                [
                    ("Level 1 contacts per grant", f"{a[2][1]} or {a[3][1]}"),
                    ("Level 2 contacts per grant", f"{b[2][1]} or {b[3][1]}"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record writes a missing replay.")
    data = deck()
    target = HERE / "replay.json"
    if sys.argv[1:] and not target.exists():
        with target.open("x") as f:
            f.write(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
    assert data == json.loads(target.read_text())
    print("All three pair-count frames match the two register books.")
