"""Register 264 and 131 on the three- and four-extra-buyer menus."""

from gzip import GzipFile, decompress
from itertools import combinations
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "acquire.py"))


def acquire(size):
    grants = {
        "-".join(map(str, s)): ((46, 14, 1), *((None, u, 1) for u in s))
        for s in combinations(SET["BUYERS"], size)
    }
    name = "stress" if size == 3 else "four"
    earlier = json.loads(
        decompress((HERE.parents[3] / "pulse" / (name + ".json.gz")).read_bytes())
    )["digests"]
    rows = {}
    for tag in "ABC":
        arm = SET["SOURCE"][tag]
        for reverse in (False, True):
            records = SET["NATIVE"]["record"](
                reverse, False, readers=(264, 131), arms=(arm,), transfers=grants
            )[arm]
            for suffix, entry in records.items():
                key = tag + "/" + suffix
                x = entry.pop("front")
                assert (
                    sha256(json.dumps(entry, sort_keys=True).encode()).hexdigest()
                    == earlier[key]
                )
                entry["front"] = x
                assert rows.setdefault(key, entry) == entry
        print(tag, len(rows), flush=True)
    assert rows.keys() == earlier.keys()
    return rows


def save(size):
    rows = acquire(size)
    payload = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("wider.json.gz" if size == 3 else "four.json.gz")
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
    for size in (3, 4):
        save(size)
