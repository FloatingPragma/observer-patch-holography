"""Mount the two native reader slots without changing the original traffic."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import Settlement, change, mount  # noqa: E402

RADAR = HERE.parent / "particle_identification/propagation/ordinary_front/radar"
listen_at = run_path(str(RADAR / "acquire.py"))["listen_at"]


def read_pair(row, arm, reverse, address=(9, 6)):
    a, path, pilots, _ = mount(
        row["level"], row["sites"][0], row["phase"], row["reverse"]
    )
    change(a, path, arm)
    readers = tuple((path + pilots)[i] for i in address)
    mesh, ids = listen_at(a, *readers)
    run = Settlement(mesh).advance(reverse=reverse)
    assert run.settled
    for u, s in zip(row["sites"], row["arms"][arm], strict=True):
        assert run.words(ids[u]).tobytes().hex() == s
    return [
        run.front[k, : int(run.credit[ids[u]])].tolist()
        for k, u in enumerate(readers)
    ]


def collect(row):
    reports = {}
    for arm in row["arms"]:
        books = read_pair(row, arm, False)
        assert books == read_pair(row, arm, True)
        reports[arm] = books
    return reports


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    data = [collect(row) for row in rows]
    file = HERE / "reports.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    else:
        assert data == json.loads(gzip.decompress(file.read_bytes()))
        print("Both readers reproduced every clock report under both traversals.")
