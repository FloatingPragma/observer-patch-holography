"""Collect three passive pairs on eight- and nine-buyer trials and controls."""

from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


READERS = ((106, 131), (170, 131), (170, 77))
MODES = ("plain", "turn", "load106", "load77")


def menu(size):
    fixed_sets = {
        8: ((0, 5, 12, 14, 25), (0, 14, 29, 31, 46)),
        9: ((0, 5, 12, 14, 25, 29), (0, 14, 25, 29, 31, 46)),
    }
    return {
        "-".join(map(str, sorted(fixed + extra))): (
            (46, 14, 1),
            *((None, u, 1) for u in sorted(fixed + extra)),
        )
        for fixed in fixed_sets[size]
        for extra in combinations((27, 44, 50, 71), 3)
    }


def collect(size):
    setup = run_path(str(HERE.parents[1] / "acquire.py"))
    # The batch reader increments existing grant keys. Make the two initially
    # unfunded recipients available in this in-memory copy of the menu.
    for row in setup["NATIVE"]["SOURCE"].values():
        funds = row["collar"]["grants"]
        for u in ("106", "77"):
            assert funds.setdefault(u, 0) == 0
    rows = {}
    grants = {
        tag + "/" + name: plan + suffix
        for tag, suffix in (
            ("plain", ()),
            ("load106", ((None, 106, 1),)),
            ("load77", ((None, 77, 1),)),
        )
        for name, plan in menu(size).items()
    }
    for rotate in (False, True):
        bank = (
            {"turn/" + name: p for name, p in menu(size).items()} if rotate else grants
        )
        for tag in "ABC":
            arm = setup["SOURCE"][tag]
            for left, right in READERS:
                for reverse in (False, True):
                    records = setup["NATIVE"]["record"](
                        reverse,
                        False,
                        readers=(left, right),
                        arms=(arm,),
                        transfers=bank,
                        turn=(106,) if rotate else (),
                    )[arm]
                    assert records.keys() == bank.keys()
                    for suffix, entry in records.items():
                        mode, buyers = suffix.split("/")
                        key = mode + "/" + tag + "/" + buyers
                        pair = entry.pop("front")
                        panel, registered = rows.setdefault(key, [entry, {}])
                        assert panel == entry
                        assert registered.setdefault(f"{left}-{right}", pair) == pair
            print(rotate, tag, len(rows), flush=True)
    assert len(rows) == 96
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("records.json.gz" if size == 8 else "nine.json.gz")
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(payload)
    assert decompress(path.read_bytes()) == payload
    print(len(rows), sha256(payload).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for size in (9, 8):
        collect(size)
