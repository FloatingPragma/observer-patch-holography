"""Record the actual contact charts out to every enrolled probe receiver."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def survey():
    panels = A["load"](HERE / "training.json.gz")
    charts = {}
    for panel_id, panel in panels.items():
        level, seed = map(int, panel_id.split("/"))
        opening = A["A"]["prepare"](level, seed=seed)
        required = {int(u) for u in panel["bids"]}
        doors = {}
        for source in panel["sources"]:
            missing = required - {source}
            queue = deque([source])
            visited = {source}
            while missing:
                u = queue.popleft()
                contacts = list(map(int, opening.near[u]))
                doors[u] = contacts
                for v in contacts:
                    if v != opening.sink and v not in visited:
                        visited.add(v)
                        missing.discard(v)
                        queue.append(v)
        charts[panel_id] = doors
    return charts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions; optional --record writes the contact rosters."
        )
    data = json.dumps(survey(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "contacts.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Verified contact-only rulers for all six openings.")
