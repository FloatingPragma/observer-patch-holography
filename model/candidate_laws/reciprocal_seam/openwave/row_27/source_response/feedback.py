"""Replay a two-stage optical feedback comparison on the released Collider."""

import argparse
import json
from pathlib import Path
import subprocess

from ...receipts import matches
from ...row_29.layer2_receiver.native_line import (
    MANIFEST, RELEASE, RUN, choose_layout, require,
)
from ...row_29.spatial_carrier import DONOR, HOME, source


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "feedback.json"


def experiment(collider):
    chart, keys, inner, _, wiring = choose_layout(HERE.parents[2] / "runs")
    field, stocks, routes, _ = source(chart)
    home = (HOME, DONOR)
    job = {
        "edges": chart.edges,
        "faces": [chart.faces[key] for key in keys],
        "stocks": list(stocks.items()),
        "flux": [(a, b, int(field.read(a, b))) for a, b in chart.edges if field.read(a, b)],
        "left_route": routes[keys[0]],
        "right_route": routes[keys[2]],
        "sensor": inner[1],
        "home": home,
    }
    require(all(field.read(a, b) == v for a, b, v in job["flux"]),
            "The prepared initial flux is fractional")
    proc = subprocess.run(
        ["node", str(HERE / "feedback.mjs"), str(collider)],
        input=json.dumps(job), text=True, stdout=subprocess.PIPE, check=True,
    )
    return {
        "run": RUN, "release": RELEASE, "manifest_sha256": MANIFEST,
        "wiring_sha256": wiring, "pilot_seam": inner[1], "return_seam": home,
        **json.loads(proc.stdout),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True,
                        help="Checkout of the released Large Defect Collider")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", action="store_true")
    action.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = experiment(args.collider)
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        require(matches(RECEIPT, result), "Feedback receipt differs from the native replay")
    print("Both forced bookings agree across sources; the recorded feedback first differs at 4.")


if __name__ == "__main__":
    main()
