"""Reacquire the same incoming receipts and buy two additional reference ranges."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
DESIGN = run_path(str(HERE / "forecast.py"))


def acquire():
    forecast = json.loads((HERE/"forecast.json").read_text())
    prior = P["load"](HERE.parent/"books.json.gz")
    result = P["acquire"](DESIGN["EXTRA"],(DESIGN["BID"],))
    assert result["panels"].keys() == forecast.keys()
    for panel, rows in result["panels"].items():
        for owner, row in rows.items():
            old = prior["panels"][panel][owner]
            assert row["prefix"] == old["prefix"] and row["blank"] == old["blank"]
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the held records.")
    raw = json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path = HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Twelve new paid journals at the same arrival cuts under both native service orders.")
