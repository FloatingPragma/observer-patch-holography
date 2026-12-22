"""Replay the observer contact census and DESI comparison with isolated Python."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import clusters
import sky


def main(write):
    astronomy = sky.evaluate()
    result = {
        "astronomy": astronomy,
        "message_channel": clusters.evaluate(
            sky.PIXEL, astronomy["flat"]["all"]["central_95"][-1]
        ),
    }
    # Cross-platform storage retains twelve significant digits.
    result = json.loads(
        json.dumps(result, allow_nan=False),
        parse_float=lambda s: float(format(float(s), ".12g")),
    )
    file = HERE / "results.json"
    if write and not file.exists():
        file.write_text(json.dumps(result, indent=2) + "\n")
    if json.loads(file.read_bytes()) != result:
        raise ValueError(
            "Contact, control or posterior result differs from its receipt"
        )
    for item in result["message_channel"]["surveys"]:
        print("largest reachable set", item["largest"], "of", item["cells"], "cells")
    for key in ("flat", "curved"):
        data = result["astronomy"][key]["all"]
        print(
            key,
            data["rows"],
            "samples, offset",
            data["offset_in_posterior_sd"],
            "posterior SD",
        )
    print(
        "One-receiver component and optimum-receiver bounds:",
        result["message_channel"]["iid_preparation"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    main(parser.parse_args().write)
