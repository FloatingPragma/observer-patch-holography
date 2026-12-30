"""A matched grant with and without permission for the exterior return."""
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "rim_run.py"))


def main():
    data = {}
    table = list(LAB["DESIGN"]["designs"](6))[2]
    for level, reverse, arm in product((202, 5), (False, True), "-fob"):
        _, readers, rings, chart, sites = LAB["DESIGN"]["layout"](level)
        bank, ids, early = LAB["LAB"]["prepare"](
            level, reverse, chart, sites, rings, arm+"--", table)
        for k in ((8,) if level == 202 else (3, 4)):
            options = ((4,), (5,), (4, 5)) if k == 4 else ((k+1,),)
            for pulses in options:
                for immediate in product((0, 1), repeat=len(pulses)):
                    key = f"{level}/{int(reverse)}/{arm}/{k}/" + "".join(
                        str(p)+str(b) for p, b in zip(pulses, immediate, strict=True))
                    actions = dict(zip(pulses, immediate, strict=True))
                    data[key] = [LAB["probe"](bank, ids, early, rings[0], readers[0],
                                              chart, reverse, k, 1, d, actions)
                                 for d in (1, 2)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "strobe.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
