"""Rerun each passive registration on the original signed books."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE.parent / "marks/acquire.py"))
PAIRS = ((110, 79), (108, 79), (170, 147), (56, 147), (110, 147), (4, 75), (4, 227))


def main():
    raw = decompress((HERE.parents[1] / "marks.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    original = json.loads(
        decompress((HERE.parent / "marks/records.json.gz").read_bytes())
    )
    result = {}
    for mode, reference in json.loads(raw).items():
        result[mode] = {}
        for pair in PAIRS:
            args = pair, mode == "1"
            opening, traces = READER["trial"](*args, False, reference)
            assert opening == original[mode]["opening"]
            assert (opening, traces) == READER["trial"](*args, True, reference)
            result[mode]["-".join(map(str, pair))] = traces
            print(mode, pair, "Both purchases, both traversals", flush=True)
    file = HERE / "registrations.json"
    encoded = json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not file.exists():
        file.write_text(encoded)
    assert file.read_text() == encoded


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes an absent archive once.")
    main()
