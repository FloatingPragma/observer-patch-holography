"""Use one exterior listener to time the two changes on the same release."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from outside import read_pair  # noqa: E402


def measure(row):
    reports = {}
    for arm in row["arms"]:
        first = read_pair(row, arm, False, (9, 1))
        assert first == read_pair(row, arm, True, (9, 1))
        reports[arm] = first[0][:32]
    return reports


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = [measure(row) for row in rows]
    file = HERE / "joint.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    else:
        assert data == json.loads(gzip.decompress(file.read_bytes()))
        print("All encounter reports agree under both traversals.")
