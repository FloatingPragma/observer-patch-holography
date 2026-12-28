"""Rebuild the working contact collar used only to count neighbourhood sizes."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
MATTER = HERE.parents[2] / "experiments/particle_identification"


def working_chart():
    native = runpy.run_path(str(MATTER / "outlets/full/run.py"))
    chart, drain = native["chart"], native["drain"]
    source = json.loads(
        gzip.decompress((MATTER / "three_deposits/books.json.gz").read_bytes())
    )
    matched = json.loads(gzip.decompress((HERE / "matched.json.gz").read_bytes()))
    todo = set(map(int, source["rosters"]["0"])) | set(
        map(int, matched["rosters"]["0"])
    )
    rows = {}
    for _ in range(3):
        frontier = set()
        for u in sorted(todo):
            peers = [v for v in chart(u) if not drain(v // 2)]
            rows[u] = peers
            frontier.update(peers)
        todo = frontier - rows.keys()
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(working_chart(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "collar.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
