"""Write the four replay cuts, or check the copy opened by the Collider."""

import argparse
import json
from math import ceil, floor
from pathlib import Path

from check import run


def interval(bounds, places=5):
    k = 10**places
    return f"{floor(k * bounds[0]) / k:.{places}f}–{ceil(k * bounds[1]) / k:.{places}f}"


def build():
    records = run()
    original = next(r for r in records if (r["arm"], r["level"]) == ("original", 202))
    shifted = next(
        r for r in records if (r["arm"], r["level"]) == ("shifted energy zero", 202)
    )

    def cut(r, setting, label, substrate, reading, values):
        a, b = (r["clocks"][name][setting] for name in ("Ada", "Bea"))
        return dict(
            label=label,
            substrate=substrate,
            observer="Ada (0) and Bea (5), bounded Level 202",
            clock=f"Ada credit {a:,} · Bea credit {b:,}",
            reading=reading,
            values=[dict(label=key, value=value) for key, value in values],
        )

    return dict(
        id="radial-origin",
        title="Can Ada locate the source and predict one more work reading?",
        rows=["OW-20", "OW-31"],
        preparation="A mounted source gives four signed energy readings. The aperture gaps are in the ratio 1, 2, 4. The readers reserve the fourth setting and allow each proposed interaction its own source centre.",
        scope="The supplied origin and absolute length unit drop out of this chamber’s shape test. The interaction, relative aperture spacings and energy response are supplied. A changed tail preserves the impulse codes while losing two optical bands. Elementary electric strength and native atomic binding remain open.",
        frames=[
            cut(
                original,
                1,
                "Read the first gap",
                "The first two settings deliver their energy words on paid contacts.",
                "The observers subtract their first energy. The unknown energy zero cancels.",
                [("Relative positions", "0 and 1 first gaps")],
            ),
            cut(
                original,
                2,
                "Fit the source centre",
                "A third energy word arrives. Each candidate fits its centre, strength and additive energy offset using these three settings.",
                "Both candidates fit the three readings. Their forecasts for the next work difference separate.",
                [
                    (
                        "Inner radius, inverse-distance fit",
                        interval(original["inner_radius_in_first_gaps"], 4)
                        + " first gaps",
                    ),
                    (
                        "Inverse-distance forecast",
                        interval(original["inverse_distance"]),
                    ),
                    (
                        "Inverse-squared-distance forecast",
                        interval(original["inverse_squared_distance"]),
                    ),
                ],
            ),
            cut(
                original,
                3,
                "Open the fourth setting",
                "Both observers receive the final energy at position seven in units of the first gap.",
                "One inverse-distance calibration fits all four readings. Every inverse-squared-distance calibration allowed by the first three misses the fourth.",
                [
                    ("Reserved work", interval(original["reserved_work"])),
                    ("Single-energy error bound", "0.002334"),
                ],
            ),
            cut(
                shifted,
                3,
                "Shift the energy zero",
                "A separate chamber trial shifts the absolute energy reference.",
                "The two observers repeat the comparison. The shifted reference preserves the separation between the forecasts.",
                [
                    ("Reserved work", interval(shifted["reserved_work"])),
                    (
                        "Inverse-distance forecast",
                        interval(shifted["inverse_distance"]),
                    ),
                    (
                        "Inverse-squared-distance forecast",
                        interval(shifted["inverse_squared_distance"]),
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = Path(__file__).with_name("replay.json")
    content = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    if args.write:
        path.write_text(content)
    else:
        assert path.read_text() == content
        print("Four replay cuts match the decoded chamber books.")
