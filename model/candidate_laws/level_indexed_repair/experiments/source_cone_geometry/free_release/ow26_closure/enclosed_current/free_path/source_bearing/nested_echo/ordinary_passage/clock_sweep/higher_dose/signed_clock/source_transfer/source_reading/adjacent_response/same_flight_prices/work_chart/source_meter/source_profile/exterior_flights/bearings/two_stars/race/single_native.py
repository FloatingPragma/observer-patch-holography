"""Give a single unit to 0 or 16 on separate copies of the B preparation."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
A = run_path(str(HERE.parent / "acquire.py"))
OUT = HERE / "single.json.gz"


def acquire():
    results = {True: {}, False: {}}

    def follow(source, label, reverse):
        if label != F["LONG"]:
            return
        for donor in (0, 16):
            trial = A["pair"](source, (donor,), reverse)
            (shot,) = trial["shots"]
            assert shot["grant"][0] == donor and shot["grant"][-1] == 1
            results[reverse][donor] = shot
            print(donor, reverse, shot["books"]["7"], shot["books"]["18"])

    A["acquire"]({}, follow=follow)
    assert results[True] == results[False] and len(results[False]) == 2
    return json.dumps(results[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive once.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print("Both grants agree on both traversals.", sha256(raw).hexdigest())
