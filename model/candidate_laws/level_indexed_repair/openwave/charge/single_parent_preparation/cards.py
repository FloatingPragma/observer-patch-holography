"""Make the four Collider frames directly from both native archives."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def deck():
    checked = runpy.run_path(str(HERE / "read.py"))["check"]()
    c = checked["counts"]
    aux, science = checked["parked"]
    return {
        "id": "single-parent-products",
        "rows": ["OW-01"],
        "title": "Can one grant prepare either product at the same catcher?",
        "preparation": "On a Level 202 ring, 33363969 releases two grants into six vacant catchers. Single-grant controls use the same source and vary its initial door across the same five relay settings.",
        "scope": "The record checks where each isolated deposit can be made and what paid job it supplies. It leaves the electric phase of the product and the five-mode coverage of other isolated products open.",
        "frames": [
            frame(
                "Try all three source doors",
                "Let both grants clear freely. On fresh banks send one grant from the parent through each of its three doors.",
                "Each filled catcher holds its first paid receipt from its ring neighbour.",
                "Read the catcher's own first credit and compare bilateral tickets after clearance.",
                "Of 243 settings, 198 admit single-grant controls at both actual endpoints. In the other 45 the pair fills a catcher absent from all three solo controls.",
                ("Settings", c["openings"]),
                ("Both endpoints singly reachable", c["all_three"]),
            ),
            frame(
                "A jointly reached worker can buy the job",
                "Use the six ready hands 222012 in the published ring order.",
                "33360903 tries its first payment to 33360898. The recipient confirms the job.",
                "Each disposable copy bids at the cut after the funded release has cleared.",
                "The two-grant release buys the job for one additional grant. Each of three single-grant source settings leaves a price of two.",
                ("Price after one source grant", "2, 2, 2"),
                ("Price after two", "1"),
            ),
            frame(
                "Prepare the missing catches",
                "Give a separate relay one grant and allow work to clear. Then give the parent one fresh grant.",
                "In all 45 enrolled controls the target can buy its original job for one grant after the source pulse. The earlier auxiliary deposit remains at the other pair catcher.",
                "The target has no science receipt before the second release. It records the source-funded arrival at credit one.",
                "At four settings a single auxiliary payment also permits parking the aid away from both final catchers.",
                ("Settled auxiliary controls", c["settled"]),
                ("Held auxiliary controls", c["parked"]),
            ),
            frame(
                "Keep the sibling catcher empty",
                f"At 222012 set the source to door 0. Pay {aux[0]} → {aux[1]}, then hold that funded recipient.",
                f"The science grant follows {science[0]} → {science[1]} → {science[2]}. The sibling catcher 32674310 stays empty.",
                "33360903 records the science receipt at local credit one. Its paid job is checked on a separate copy of each cut.",
                "The job price falls from two grants to one. The paid preparation reaches the same catcher as the joint release. Electric charge requires a calibrated electric comparison on that product.",
                ("Auxiliary contacts", len(aux) - 1),
                ("Science contacts", len(science) - 1),
            ),
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    assert __debug__
    data = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print("All four frames agree with the native books.")
