"""Replace only the list of direct chamber loads for one masked transfer standard."""

import argparse
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
STEP = HERE.parents[3] / "photon/phase_pairs/chamber/loading/step"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    key = json.loads((HERE / "preparations.json").read_text())

    def loads():
        for slot, (lower, sign, rephased) in key.items():
            relative = 1 if sign == 0 else complex(-0.5, sign * sqrt(3) / 2)
            common = (complex(3, 4) / 5 if rephased else 1) / sqrt(2)
            yield slot, {lower: common, lower + 1: common * relative}

    run = run_path(str(STEP / "acquire_step.py"))["run"]
    with patch.dict(run.__globals__, preparations=loads):
        raw = run()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print("Reproduced all eight anonymous detector exposures.")


if __name__ == "__main__":
    assert __debug__
    main()
