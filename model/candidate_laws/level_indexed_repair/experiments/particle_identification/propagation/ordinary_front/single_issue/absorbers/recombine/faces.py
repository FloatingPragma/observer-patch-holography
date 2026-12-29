"""Pay each physical face station once on an independent copy at full clearance."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE / "capture.py"))
CATCH_FACE = (1617, 1640, 1577, 1936, 2033, 1992)


def take():
    rows = {}
    sites = sorted(set(CATCH_FACE).union(*ACQ["FACES"]))

    def probe(key, bank, ids):
        i, j, mode = key
        funds = [ids[u] for u in sites for _ in range(2)]
        fork = ACQ["reserve"](bank, funds)
        ACQ["admit"](fork, funds, limit=0)
        tickets = [ACQ["BASE"]["pay"](fork, ids[u]) for u in sites]
        assert all(tickets)
        rows[f"{i}{j}/{mode}"] = tickets

    books = ACQ["take"](probe)
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    assert raw == gzip.decompress((HERE / "books.json.gz").read_bytes())
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(take(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "faces.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("432 paid first-door assays, read after full clearance, match their archive.")
