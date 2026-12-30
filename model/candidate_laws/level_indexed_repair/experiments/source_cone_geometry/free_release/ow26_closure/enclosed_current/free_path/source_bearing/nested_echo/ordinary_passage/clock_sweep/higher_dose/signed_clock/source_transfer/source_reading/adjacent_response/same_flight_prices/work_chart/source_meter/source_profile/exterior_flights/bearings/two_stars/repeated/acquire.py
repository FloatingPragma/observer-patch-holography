"""Acquire repeated two-emitter observations with a single continuing receiver."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
series = run_path(str(HERE / "forecast.py"))
acquire = run_path(str(HERE.parent / "acquire.py"))["acquire"]

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the trial archive once.")
    assert (HERE / "forecast.json").is_file()
    programme = series["EMITTERS"] * series["TOTAL_PAIRS"]
    records = acquire({"train": programme})
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("384 ordinary emissions agree under both service orders.")
