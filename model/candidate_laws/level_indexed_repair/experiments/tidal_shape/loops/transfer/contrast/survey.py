"""Audit one-unit alternatives to the two-unit B purchase at constant total cost."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
B = "4,1,1,0,0"


def scan(reverse):
    buyers = sorted(map(int, LAB["SOURCE"][B]["collar"]["grants"]))
    cases = {f"{i}-{j}": ((i, j, 1),) for i, j in permutations(buyers, 2)}
    cases["split"] = ((44, 5, 1), (44, 14, 1))
    records = LAB["record"](reverse, False, (110, 83), transfers=cases, arms=(B,))[B]
    records["reversed"] = LAB["record"](
        reverse, True, (110, 83), transfers={"split": cases["split"]}, arms=(B,)
    )[B]["split"]
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    data = scan(False)
    assert data == scan(True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "survey.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest(), file.stat().st_size)
