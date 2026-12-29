"""Generate the held-frequency and held-motion comparisons for the Collider."""

import json
from math import floor, ceil
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def show(bounds, places):
    scale = 10**places
    a, b = floor(bounds[0] * scale), ceil(bounds[1] * scale)
    return f"{a / scale:.{places}f} to {b / scale:.{places}f}"


def build():
    data = run_path(str(HERE / "read.py"))["audit"]()

    def value(label, number):
        return {"label": label, "value": number}

    return {
        "id": "long-wave-motion",
        "rows": ["OW-02", "OW-30"],
        "title": "Predict a moving packet from two standing waves",
        "preparation": "Remove binding and the drive in the mounted chamber. Time the four longest enrolled waves. On an independent moving packet open two complementary phase ports one bin apart.",
        "scope": "The dynamics and meters are mounted apparatus. Ordinary repair carries the readings on the observers’ own books.",
        "frames": [
            dict(
                label="Wait for a slow phase difference",
                substrate="One localized pump prepares each packet. The 4,095 spatial gratings identify its standing component.",
                observer="Ada and Bea compare the surviving field with a nearby frequency reference. Half-wave numbers 32, 64 and 96 calibrate the massive fit. Mode 128 is withheld.",
                clock="The short reading sets the phase branch. Then wait 64 and 256 chamber dwells. Each observer records the reports on a separate receipt clock.",
                reading="The longer dwell resolves a small, reproducible failure of the massive fit at a wavelength of 64 bins. A known massive reference passes.",
                values=[
                    value(
                        "Predicted fourth frequency", show(data["free"]["predicted"], 9)
                    ),
                    value("Read fourth frequency", show(data["free"]["measured"], 9)),
                ],
            ),
            dict(
                label="Use the first and third waves",
                substrate="The nearest-neighbour hopping shape has an unknown scale and frequency zero.",
                observer="Use only two frequency readings to determine its scale. Predict the fourth frequency before reading that packet.",
                clock="Keep the earlier spatial and dwell standards for the held observation.",
                reading="The hopping prediction covers the held reading. Its independently measured scale also predicts travelling motion.",
                values=[
                    value("Hopping scale", show(data["free"]["kinetic"], 6)),
                    value("Held frequency prediction", show(data["free"]["local"], 9)),
                ],
            ),
            dict(
                label="Reverse a freely coasting packet",
                substrate="Apply a closed, half or full phase grating to the independently timed 63-bin packet between two free coasts.",
                observer="Two complementary phase outputs compare one-bin-shifted copies. Combine their difference with the hopping scale and then open the earlier centroid books.",
                clock="The four predictions cover the initial and three post-grating unit dwells. The interior wall bound applies over the whole flight.",
                reading="The closed grating allows the packet to continue, the half grating stops it to resolution and the full grating reverses it.",
                values=[
                    value("Before grating, predicted", show(data["coasts"][0][0], 6)),
                    value(
                        "After full grating, predicted", show(data["coasts"][3][0], 6)
                    ),
                    value(
                        "After full grating, observed", show(data["coasts"][3][1], 6)
                    ),
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions. --write regenerates the replay.")
    deck = build()
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(dest.read_text()) == deck
