"""Read the same return contacts after orienting the axis by the initial signed pair."""

from math import log, sqrt
from multiprocessing import Pool
import json
from pathlib import Path
import sys

from . import measure

RELEASES = [(50600000, 2048), (50700000, 12288)]


def groups(record):
    for name, mode, slot, rows in record["rows"]:
        for g, group in ((1, 2), (-1, 4)):
            # Score the certainties on the nearer axis. Undo this sign change
            # when reporting Y in the original coordinates.
            subset = [[i, j, k, g*sign, n] for i, j, k, sign, n in rows if i == group]
            count, _, (x, y, z), ok, bad = measure.estimate(mode, slot, subset)
            yield (name, mode, slot, g), (count, sqrt(2*log(7680)/count), (x, g*y, z), ok, bad)


def records():
    return [json.loads(line) for line in Path(__file__).with_name("oriented.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        if not __debug__:
            raise RuntimeError("Enable assertions")
        with Pool(6) as pool:
            for level, args in enumerate(RELEASES):
                row = measure.release(sys.argv[1], pool, level, *args, align=True)
                print(json.dumps(row, separators=(",", ":")), flush=True)
    else:
        for record in records():
            for (name, mode, slot, g), (n, d, scores, ok, bad) in groups(record):
                if slot:
                    print(name, mode, g, n, "%.6f" % d, *(round(x, 6) for x in scores), ok, bad)
