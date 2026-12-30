"""Record both local clocks through a single predeclared quiet gap at the beacon."""

from functools import partial
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = {}
    for width in (14, 18):
        for after, extra in ((11, 97), (23, 53)):
            train = partial(BASE["train"], pause=(after, extra))
            data[f"{width}/{after}/{extra}"] = BASE["MOUNT"]["capture"](
                width, readout=train
            )
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print("Locked pause and held relocation reproduce on both collars.")
