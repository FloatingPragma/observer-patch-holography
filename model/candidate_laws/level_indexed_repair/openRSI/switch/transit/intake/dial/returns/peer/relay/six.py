"""Collect six- and seven-buyer controls with mutual credit marks at 131 and 170."""

from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def menu(number=6):
    fixed_sets = {
        6: ((0, 12, 29), (5, 14, 31)),
        7: ((0, 14, 25, 31), (5, 12, 29, 46)),
    }
    return {
        "-".join(map(str, sorted(fixed + extra))): (
            (46, 14, 1),
            *((None, u, 1) for u in sorted(fixed + extra)),
        )
        for fixed in fixed_sets[number]
        for extra in combinations((27, 44, 50, 71), 3)
    }


def collect(number, name):
    setup = run_path(str(HERE.parent / "acquire.py"))
    rows = {}
    for tag in "ABC":
        arm = setup["SOURCE"][tag]
        for reverse in (False, True):
            records = setup["NATIVE"]["record"](
                reverse, False, readers=(170, 131), arms=(arm,), transfers=menu(number)
            )[arm]
            assert records.keys() == menu(number).keys()
            for suffix, entry in records.items():
                key = tag + "/" + suffix
                assert rows.setdefault(key, entry) == entry
        print(tag, len(rows), flush=True)
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"{name}.json.gz"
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
    collect(6, "six")
    collect(7, "seven")
