"""Extend the two local pulse trains without changing the reference repair."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SET = run_path(str(HERE.parent / "returns/peer/acquire.py"))


def acquire():
    grants = {
        str(n): ((46, 14, 1), *((None, u, n) for u in SET["BUYERS"]))
        for n in (1, 2, 3, 4, 5, 7, 10, 14)
    }
    rows = {}
    for tag in "ABC":
        arm = SET["SOURCE"][tag]
        for readers in ((170, 131), (170, 135)):
            for reverse in (False, True):
                batch = SET["NATIVE"]["record"](
                    reverse, False, readers=readers, arms=(arm,), transfers=grants
                )[arm]
                for suffix, entry in batch.items():
                    key = tag + "/" + suffix
                    marks = entry.pop("front")
                    record = rows.setdefault(key, dict(panel=entry, marks={}))
                    assert record["panel"] == entry
                    assert record["marks"].setdefault(str(readers[1]), marks) == marks
        print(tag, len(rows), flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    payload = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "trains.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(payload, mtime=0))
    assert decompress(path.read_bytes()) == payload
    print(len(payload), sha256(payload).hexdigest(), flush=True)
