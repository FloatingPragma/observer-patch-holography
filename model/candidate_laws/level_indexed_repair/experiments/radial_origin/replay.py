"""Write the replay cuts, or check the copy opened by the Collider."""

import argparse
import json
from math import ceil, floor
from pathlib import Path

from check import run
from independent_ruler.analyse import run as read_rulers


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

    deck = dict(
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

    rulers = {r["label"]: r for r in read_rulers() if r["level"] == 202}

    def ruler_cut(label, arm, word, substrate, reading, values):
        return dict(
            label=label,
            substrate=substrate,
            observer="Ada (0) and Bea (5), bounded Level 202",
            clock=" · ".join(
                f"{who} credit {dates[word]:,}" for who, dates in arm["credits"].items()
            ),
            reading=reading,
            values=[dict(label=k, value=v) for k, v in values],
        )

    wide, narrow, warped = [rulers[k] for k in ("original", "steeper", "warped")]
    deck["preparation"] += (
        " A second experiment hides all four settings and gives the observers an independent ordered grating calibration."
    )
    deck["scope"] = (
        "A calibrated bench actuator supplies a length comparison. The signed work, grating and binding operator are mounted. Native charge-selective binding and the elementary coupling remain open."
    )
    deck["frames"].extend(
        [
            ruler_cut(
                "Measure the unknown gaps [OW-20]",
                wide,
                2,
                "On a source-off copy a swap and a grating compare each setting with the first.",
                "Both readers locate the settings by matching three phase gaps against 160 measured translations. The source origin remains free.",
                [
                    ("Offsets in actuator steps", str(wide["offsets"])),
                    ("Allowed starting positions", str(wide["start_count"])),
                ],
            ),
            ruler_cut(
                "Compare the same eight work words [OW-20]",
                narrow,
                10,
                "Two mounted potentials give identical signed work words at all four settings.",
                "The independently measured spacings change the fourth-work prediction. The narrow settings select the steeper potential.",
                [
                    ("Narrow offsets", str(narrow["offsets"])),
                    (
                        "Inverse-distance forecast",
                        interval(narrow["registered_fits"][0]["work"]),
                    ),
                    (
                        "Inverse-squared-distance forecast",
                        interval(narrow["registered_fits"][1]["work"]),
                    ),
                    ("Observed", interval(narrow["reserved"])),
                ],
            ),
            ruler_cut(
                "Recover the shape through a warped ruler [OW-20]",
                warped,
                10,
                "A nonlinear grating on the narrow chamber duplicates all eleven main words of the wide chamber.",
                "Only one placement survives the independent ordered calibration. It restores the narrow offsets and the steeper work prediction.",
                [
                    ("Compatible placements", str(warped["start_count"])),
                    ("Offsets", str(warped["offsets"])),
                    (
                        "Local grating codes, min to max",
                        " to ".join(map(str, warped["step_codes"])),
                    ),
                ],
            ),
        ]
    )
    return deck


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
        print("All replay cuts match the decoded chamber books.")
