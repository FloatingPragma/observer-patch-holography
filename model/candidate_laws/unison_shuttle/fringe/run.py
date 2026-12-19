"""Complete settlements. Reuse storage for files that compare byte for byte."""

from pathlib import Path
import sys
import json
from shutil import copyfile
from tempfile import TemporaryDirectory

from .probe import Instrument, N
from .. import run, records
from ..twins.run import starts, BRANCHES

HERE = Path(__file__).parent
ORIGINAL = HERE.parent / "twins" / "sample"
PIN = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"
digest = records.booking.digest


def repeat(repo, target):
    if digest(ORIGINAL / "manifest.json") != PIN:
        raise ValueError("wrong original")
    old = json.loads((ORIGINAL / "manifest.json").read_bytes())
    with TemporaryDirectory() as tmp:
        base = Path(tmp) / "new"
        run.run(
            repo,
            base,
            starts(),
            policies=("shuttle",),
            settings=tuple(BRANCHES),
            continuations=BRANCHES,
            instrument=Instrument,
        )
        data = json.loads((base / "manifest.json").read_bytes())
        if {
            k: v for k, v in data.items() if k not in ("measurements", "instrument")
        } != old:
            raise ValueError("native execution changed")
        seals = json.loads((ORIGINAL / "receipts.json").read_bytes())
        for key, expected in old["cases"].items():
            if records.receive(base, key, expected)[3] != seals[key]:
                raise ValueError("native seal changed")
            for name in expected["files"]:
                if (base / key / name).read_bytes() != (
                    ORIGINAL / key / name
                ).read_bytes():
                    raise ValueError("changed native bytes")
        target.mkdir(parents=True, exist_ok=False)
        for key in data["cases"]:
            (target / key).mkdir(parents=True)
            copyfile(base / key / "counts.npz", target / key / "counts.npz")
        data.update(native=PIN, fringe_plan=digest(HERE / "PLAN.md"), trials=N)
        (target / "manifest.json").write_text(json.dumps(data, indent=1) + "\n")
        print(len(data["cases"]), digest(target / "manifest.json"))


if __name__ == "__main__":
    repeat(Path(sys.argv[1]), Path(sys.argv[2]))
