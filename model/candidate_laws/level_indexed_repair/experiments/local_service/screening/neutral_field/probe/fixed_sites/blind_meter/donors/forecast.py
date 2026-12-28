"""Fix donor predictions using only the previously commissioned roster."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signed_parity import compare_calibrations, inventory, parity_basis  # noqa: E402


def table():
    books = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    doors = books["6200/standard"]["doors"]
    binary = parity_basis(doors)["siteSignatures"]
    calibration = compare_calibrations(doors)
    _, weights, _ = inventory(doors)
    donors = {}
    for u, word in enumerate(binary):
        selected = ((word >> 2) ^ (word >> 4)) & 1
        trit = (weights[u] + 1) % 3 - 1
        donors[str(u)] = [
            word,
            selected,
            trit,
            (3 * selected + 4 * trit) % 6,
            calibration["compatibleOddBySite"][u],
        ]
    donors["blank"] = [0, 0, 0, 0, 0]
    assert len(donors) == 39
    return donors


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    out = table()
    raw = json.dumps(out, separators=(",", ":"), sort_keys=True) + "\n"
    path = HERE / "forecasts.json"
    if args.record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    for key in ("blank", "22", "28", "35", "37"):
        print(key, out[key])
