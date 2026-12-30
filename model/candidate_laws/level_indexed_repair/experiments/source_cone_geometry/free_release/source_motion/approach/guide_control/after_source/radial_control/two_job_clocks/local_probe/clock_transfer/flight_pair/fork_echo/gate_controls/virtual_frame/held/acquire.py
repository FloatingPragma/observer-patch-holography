"""Buy W's held ruler readings at the K21 shutter on 32 native preparations."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PORTS = run_path(str(HERE.parents[1] / "ports.py"))
W = 82631996098781074868989413504096379978550585370535152410581099409300723904538918228148651304964410605948901503127919788049


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = PORTS["acquire"](21, include_pilot=True, extra_home=W)
    assert len(raw) == 32 and all(row["members"][-1] == W for row in raw.values())
    body = json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "six-21.json.gz"
    if args.record:
        packed = gzip.compress(body, mtime=0)
        with path.open("xb") as stream:
            stream.write(packed)
    assert gzip.decompress(path.read_bytes()) == body
    print("32 sixth-station signed surveys at both doses.")
