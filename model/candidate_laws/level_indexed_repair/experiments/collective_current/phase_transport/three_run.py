"""Two new preparations with three changes at once."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "acquire.py"))
lab = run["lab"]
FILE = HERE / "three.json.gz"


def trials():
    yield from product((5, 202), range(3), (False, True), "AB", ("three",))


def prepare_three(level, rotation, mode, setting, wide=False):
    assert setting == "three"
    sides, excess = lab["setup"](level, rotation, mode, "blank", wide)
    _, xy, _ = lab["chart"](level, rotation)
    homes = {x: h for h, x in xy.items()}
    if mode == "B":
        sign, r, ends = 1, (-1, 1), [(0, 0), (-2, -1)]
    else:
        sign, r, ends = -1, (0, 0), [(-1, -2), (1, -1)]
    for h in lab["discs"]["near"](homes[r]):
        sides[h] = (sides[h] + sign) % 3
    for x in ends:
        excess[homes[x]] += sign
        excess[homes[r]] -= sign
    assert min(excess.values()) >= 0 and max(excess.values()) <= 3
    return sides, excess


def replay(wide):
    template = run_path(str(lab["legacy"] / "mirror_run.py"))["template"]
    for design in trials():
        first, inner, _ = run["capture"](template, design, False, prepare_three, wide)
        second, outer, _ = run["capture"](template, design, True, prepare_three, wide)
        assert first == second
        if design[0] == 5:
            assert inner == outer
        yield design, inner, outer, first


if __name__ == "__main__":
    wide = "--wide" in sys.argv
    if wide:
        sys.argv.remove("--wide")
        FILE = HERE / "wider.json.gz"
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay(wide)), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
