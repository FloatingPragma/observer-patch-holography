"""Transfer the frozen count rule to unseen waits and launch paths."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
trial = run_path(str(HERE / "acquire.py"))["native_trial"]


def acquire():
    records = {}
    for rad in (48, 56, 60):
        for rev in (0, 1):
            for gap in (2, 4, 6):
                for arm in ("three", "first_two", "blank"):
                    for wait in ("prompt", "period", "third", "fourth"):
                        design = ("three", gap, 1, rad, rev, "last", arm)
                        records[f"{rad}/{rev}/{gap}/{arm}/{wait}"] = trial(
                            design, wait, blind=True
                        )
            print(rad, rev, flush=True)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    payload = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "transfer.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(path.read_bytes())
