"""Move a second unit from 46 to 14, checking all original registrations too."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "listener_native.py"))


def acquire():
    result = {}
    for priority in (False, True):
        books = L["record"](False, priority, shifts=(2,))
        assert books == L["record"](True, priority, shifts=(2,))
        for arm, runs in books.items():
            result.setdefault(arm, {})[str(int(priority))] = runs["twice"]
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates the archive once.")
    raw = acquire()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    assert L["measure"]() == decompress((HERE.parent / "listener.json.gz").read_bytes())
    print("Original twelve and six additional preparations agree in both traversals.")
