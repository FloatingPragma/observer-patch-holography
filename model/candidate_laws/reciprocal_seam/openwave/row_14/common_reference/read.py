"""Compare commissioned releases, transfer clocks and persistent responses."""

import argparse
import json
from .camera import charge_records, HERE
from .finite import level1
from .network import require

RESULT = HERE / "record.json"


def report():
    camera = charge_records()
    small = level1()
    require(camera["minimum"] == "17/108", "local lower bound")
    require(
        max(b[1] for row in camera["cross_layout"] for b in row) < -2000000,
        "cross-layout shift",
    )
    return dict(interval_scale=camera["scale"], level202=camera, level1=small)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    make = parser.parse_args().create
    r = report()
    raw = json.dumps(r, indent=1) + "\n"
    if make:
        with RESULT.open("x") as f:
            f.write(raw)
    else:
        require(RESULT.read_text() == raw, "record mismatch")
    for w in r["level202"]["layouts"]:
        print(
            "Level 202",
            w["gradient_pair_N_minus_P"],
            [p["gradient_N_minus_P"] for p in w["probes"]],
        )
    print("Cross", r["level202"]["cross_layout"])
    print("Level 1", [w["contrast"] for w in r["level1"]["layouts"]])
