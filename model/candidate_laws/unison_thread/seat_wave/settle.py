"""No imposed disturbances. Keep receipts to verify each complete regeneration."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from ..seat_stress import innovation, settle

s = settle.s
HERE = Path(__file__).parent
BOOK = {str(i): i for i in range(1922001, 1922004)}
FILE = HERE / "receipts.json"
RESERVED = {str(i): i for i in range(1932001, 1932007)}
FUTURE = HERE / "validation.json"
CHECKS = {str(i): i for i in range(1942001, 1942007)}
FILTER = HERE / "sequential.json"
MIX = {str(i): i for i in range(1952001, 1952004)}
JOINT = HERE / "mixture.json"
LAUNCH = {str(i): i for i in range(1962001, 1962004)}
MOTION = HERE / "launch_receipts.json"


def pin():
    return dict(**settle.pin(), wave=s.digest(HERE / "PLAN.md"))


def reserve_pin():
    return dict(**pin(), forecast=s.digest(HERE / "FORECAST_PLAN.md"))


def filter_pin():
    return dict(**reserve_pin(), sequential=s.digest(HERE / "FILTER_PLAN.md"))


def mix_pin():
    return dict(**pin(), mixture=s.digest(HERE / "MIX_PLAN.md"))


def launch_pin():
    return dict(**mix_pin(), launch=s.digest(HERE / "LAUNCH_PLAN.md"))


def generate(repo, book, identity):
    with TemporaryDirectory() as tmp:
        target = Path(tmp) / "view"
        s.repeat.generate(repo, target, book, identity, task=settle.one)
        obj = json.loads((target / "manifest.json").read_bytes())
        for case in obj["cases"].values():
            del case["file"]
        print(json.dumps(obj, indent=2))


def records():
    yield from innovation.records()
    yield from verified(FILE, BOOK, pin())


def verified(path, book, identity):
    obj = json.loads(path.read_bytes())
    cases = obj.pop("cases")
    if list(cases) != list(book) or obj != identity:
        raise ValueError("source")
    for key, seed in book.items():
        sample = s.law.simulate(2, seed, late=True)
        _, receipt = settle.packet(sample)
        if receipt != cases[key]:
            raise ValueError("different complete history")
        head, tape, _, _ = s.law.deliver(*sample, 0)
        yield key, head, tape


if __name__ == "__main__":
    if "--launch" in sys.argv:
        generate(Path(sys.argv[1]), LAUNCH, launch_pin())
    elif "--mix" in sys.argv:
        generate(Path(sys.argv[1]), MIX, mix_pin())
    elif "--filter" in sys.argv:
        generate(Path(sys.argv[1]), CHECKS, filter_pin())
    elif "--reserved" in sys.argv:
        generate(Path(sys.argv[1]), RESERVED, reserve_pin())
    else:
        generate(Path(sys.argv[1]), BOOK, pin())
