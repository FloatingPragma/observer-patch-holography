"""Settle both withheld exterior hands using the original free-release mounts."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FREE = (HERE.parents[1] / "particle_identification/joint/field_probe_x"
        / "reversible_command/continuation/lattice/same_clock/peer/free_release")
PRICES = "dd8b029845e51c17ba2d51d714fc9d58239c38e2ae83b616ae3d6695115f4bf3"


def capture(rig, width, sense):
    chart = {}
    runs = {}
    for hand in (1, 2):
        panel = {}
        for start in product(range(3), repeat=4):
            bank = rig["run"](width, sense, start, hand, rig["SWITCH"])
            assert bank.settled and not bank.mask.any()
            panel["".join(map(str, start))] = rig["capture"](bank, chart)
        runs[str(hand)] = panel
    return dict(chart=chart, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    assert sha256((HERE / "prices.json").read_bytes()).hexdigest() == PRICES
    rig = run_path(str(FREE / "acquire.py"))
    left, right = (capture(rig, *mount) for mount in rig["MOUNTS"])
    assert left == right
    original = json.loads(decompress((FREE / "books.json.gz").read_bytes()))
    for u, ports in left["chart"].items():
        if str(u) in original["chart"]:
            assert ports == original["chart"][str(u)]
    raw = json.dumps(left, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "transfer.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
