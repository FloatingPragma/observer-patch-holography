"""Capture ordinary calibration first, or held records after the independent forecast."""

import argparse
from native import collect, save

cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument("phase", choices=("ordinary", "held"))
cli.add_argument("--write", action="store_true")
if __name__ == "__main__":
    args = cli.parse_args()
    result = collect(args.phase)
    save(args.phase + ".json.gz", result, args.write)
    print(args.phase, len(result["rows"]), "independent material panels")
