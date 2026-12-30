"""Acquire the held funding calendar on one native four-home bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BANK = run_path(str(HERE.parent / "continuous/acquire.py"))


def acquire(plan):
    paid = BANK["acquire"]([*BANK["F"]["WARM"], *plan["payers"]])
    assert (
        paid["collector"]
        == len(paid["funding"])
        == len(plan["payers"]) + len(BANK["F"]["WARM"])
    )
    return json.dumps(paid, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument("--fixed-rate", action="store_true")
    choice.add_argument("--active", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    prefix = "fixed-" if args.fixed_rate else ""
    if args.active:
        prefix = "active-"
        plan = run_path(str(HERE / "read.py"))["active_plan"]()
    else:
        plan = json.loads((HERE / (prefix + "forecast.json")).read_text())
    raw = acquire(plan)
    path = HERE / (prefix + "books.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All", json.loads(raw)["collector"], "native purchases reproduced.")
