"""Independent instruments on paired and split releases."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
tickets = runpy.run_path(str(HERE / "tickets.py"))
FLAGS = (False, True)
CASES = list(product((7482, 27281), FLAGS, (4, 5), FLAGS, FLAGS))


def records():
    raw = gzip.decompress((HERE / "release.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "825c3e76305f701d45cf1cd1110a32729d6d8f358217209d1e1c3440ce2d4e6a"
    for case, (config, digest, body) in zip(CASES, json.loads(raw), strict=True):
        assert tuple(config) == case and len(bytes.fromhex(digest)) == 32
        assert set(map(int, body)) == set(range(38))
        yield case, {int(h): site for h, site in body.items()}


def score():
    totals = Counter()
    for (_, _, turns, left, right), sites in records():
        interval, = tickets["predict"](sites, 3, (1, 2))
        hits, _, _ = tickets["counts"](sites[5])
        x, y = hits[1], hits[2]
        actual = y[0] - x[0]
        # An intervening receipt separates two issues even if their door
        # ordinals happen to match. Verify the actual emission groups.
        issues = [peers for issue, peers in tickets["clock"]["groups"](sites[0]) if issue]
        assert issues[0] == (5, 3, 11)
        if left == right:
            assert issues[1][:2] == (5, 3)
        else:
            assert issues[1] == (5,) and issues[2][0] == 3
        assert (interval, actual) == (2 - (left and right), 2 - (left or right)), (
            turns, left, right, interval, actual)
        totals[interval, actual] += 1
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(score())
