"""Add B on the existing radius-two meter, retaining every original purchase."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
B = 32670739


def acquire():
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert LAB["P"]["B"] == B
    result = {}
    for key, old in original.items():
        mount, sense, width = key.split("/")
        row = LAB["campaign"](mount, int(width), int(sense), extra_buyer=B)
        extra = {}
        for name, panel in row["panels"].items():
            wide = panel["surveys"][2]
            assert wide["ends"][-1] == B
            wide["ends"] = wide["ends"][:-1]
            extra[name] = wide["rows"].pop(str(B))
        assert json.loads(json.dumps(row)) == old
        result[key] = extra
        print(key, len(extra), flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
