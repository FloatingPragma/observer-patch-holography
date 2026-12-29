"""Mount the always-deferred donor-2 gate on the original funded pulse."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE.parents[2] / "acquire.py"))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    # The four local source categories are unchanged. No category triggers this
    # mounted release until the late service, when the ordinary funding is spent.
    rows = source["run"](("defer",))
    assert len(rows) == 32
    for row in rows.values():
        assert row["extraHeld"] == 1 and row["earlyCatch"] + row["lateCatch"] == 12
        assert row["herald"]["sourcesAt4"] == [13, 15]
    raw = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "deferred.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Verified deferred funding, readback and all twelve arrivals on both arms and all placements."
    )
