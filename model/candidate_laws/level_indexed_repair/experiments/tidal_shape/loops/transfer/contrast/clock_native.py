"""Replay the source cut and collect paired marks for two local intervals."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
B = "4,1,1,0,0"


def collect(tags, readers):
    plans = {
        tag: ((46, 14, 1),) + tuple((None, u, 1) for u in map(int, tag.split("-")))
        for tag in tags
    }

    def get(reverse):
        return LAB["record"](reverse, False, readers, transfers=plans, arms=[B])[B]

    records = get(False)
    assert records == get(True)
    return records


def paired(tags, first, second, receiver):
    rows = collect(tags, first)
    for tag, other in collect(tags, second).items():
        one = rows[tag].pop("front")
        two = other.pop("front")
        assert rows[tag] == other
        rows[tag]["traces"] = [one[receiver], two[receiver]]
    return rows


def main():
    menu = (0, 5, 12, 14, 25, 27, 29, 31, 44, 46)
    tags = [f"{a}-{b}-{c}" for a, b in combinations(menu, 2) for c in (50, 71)]
    trials = paired(tags, (106, 77), (106, 143), "106")
    tests = paired(("29-50", "29-29-50", "29-29-29", "0-12"), (54, 79), (52, 79), "79")
    raw = json.dumps([trials, tests], sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "clocks.json.gz"
    if "--record" in sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(len(trials), len(tests), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    main()
