"""Read acknowledged round trips on the same Level 202 calibrated forks."""

import argparse
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE.parent / "fork.py"))
TRAIN = run_path(str(HERE / "acquire.py"))


def surveys(bank, chart, homes):
    y, f, o, _ = homes
    return [
        TRAIN["expose"](bank, chart, path, mode)
        for path in ((f, y), (y, f), (f, y, o), (o, y, f))
        for mode in ("on", "wait", "break")
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    TRAIN["CLOCK"]["LAB"]["archive"](
        HERE / "fork.json.gz", FORK["acquire"](14, surveys), options.record
    )
    print("Checked the four Level 202 preparations at O's K21 return")
