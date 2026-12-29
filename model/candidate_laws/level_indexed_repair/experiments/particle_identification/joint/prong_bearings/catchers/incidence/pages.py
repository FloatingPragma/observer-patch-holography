"""Ask K for its retained originals after exactly one payment from J."""

import argparse
import gzip
from itertools import permutations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
order = runpy.run_path(str(HERE / "order.py"))
J = order["J"]


def acquire(width):
    out = []
    controls = set(product((0, 1), (0, 2), (0, 4)))
    panels = sorted(controls | set(permutations((1, 2, 4, 8, 16), 3)))
    for priority in range(2):
        bare, ids, roster = order["apparatus"](width, priority)
        runs = []
        for labels in panels:
            pair = []
            for early in (0, 1):
                setup = bare, ids, J, J, "marked", early
                record = order["experiment"](*setup, False, labels)
                assert order["experiment"](*setup, True, labels) == record
                pair.append(record)
            runs.append(dict(labels=labels, pair=pair))
        out.append(dict(priority=priority, roster=roster, runs=runs))
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = acquire(5)
    assert records == acquire(9)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "pages.json.gz"
    if args.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both priorities, apertures and traversal orders reproduced the pages.")
