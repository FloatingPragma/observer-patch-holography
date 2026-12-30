"""Change one first direction or those at both ends of a contact."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
moving = run_path(str(HERE / "moving_run.py"))
probe = moving["probe"]
FILE = HERE / "traffic.json.gz"
SECOND = HERE / "contacts.json.gz"


def trials(paired=False):
    panel = probe["rim"](202, 0)
    choices = sorted(panel.keys() - {(0, 0)})
    assert len(choices) == 18
    assert not set(choices).intersection(point for row in moving["CHANGES"][:2] for point in row[:3])
    if not paired:
        yield from product(choices, (-1, 1), range(4))
        return
    lab = moving["lab"]
    contacts = [(x, y) for x in choices for d in lab["STEPS"]
                if (y := lab["add"](x, d)) in choices]
    assert len(set(contacts)) == len(contacts) == 18
    yield from product(contacts, product((-1, 1), repeat=2), range(4))


def replay(paired=False):
    template = run_path(str(moving["lab"]["legacy"] / "mirror_run.py"))["template"]
    for x, sign, launch in trials(paired):
        tilts = tuple(zip(x, sign, strict=True)) if paired else ((x, sign),)
        design = 202, 0, False, launch
        options = dict(radius=5, hands=moving["HANDS"], counts=moving["COUNTS"],
                       changes=moving["CHANGES"][:2], tilts=tilts)
        first, inner = probe["capture"](template, design, False, 18, **options)
        second, outer = probe["capture"](template, design, True, 18, **options)
        assert first == second
        yield [x, sign, launch], inner, outer, first


if __name__ == "__main__":
    paired = "--contacts" in sys.argv
    if paired:
        sys.argv.remove("--contacts")
        FILE = SECOND
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay(paired)), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
