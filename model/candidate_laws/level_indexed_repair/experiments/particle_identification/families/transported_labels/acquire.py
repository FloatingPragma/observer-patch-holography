"""Acquire the same-rooted first handoffs, opposite onward choices and quiet twins."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
CAT = runpy.run_path(str(HERE / "labels.py"))
ACT = runpy.run_path(str(HERE.parent / "face_returns/bounded_charge/acquire.py"))


def settings(large, rows):
    for j, g in enumerate(large):
        yield f"region{j}", g, g[-2]
    for j, (u, v) in enumerate(CAT["TRIALS"]):
        for final in rows[v]:
            yield f"branch{j}/{final}", [u, v], final
    u, v = CAT["NEUTRAL"]
    yield "neutral", [u, v], u


def run():
    names, rows, q, rigid, trit, large = CAT["study"]()
    results = []
    for priority in (False, True):
        mesh = ACT["SMALL"]["prepare"](202, stock=1, reverse_priority=priority)
        assert mesh.names == names
        assert set(rows) == {u for u in range(mesh.sink) if mesh.active[u]}
        assert all(mesh.near[u].tolist() == vs for u, vs in rows.items())
        records = {}
        for name, guide, final in settings(large, rows):
            # The shared service function chooses an outgoing *door* using three
            # arbitrary setting codes. Neither charge meter enters native repair.
            door_codes = {v: j - 1 for j, v in enumerate(rows[guide[-1]])}
            records[name] = ACT["exposure"](
                mesh, guide, door_codes[final], rows, door_codes
            )
        results.append(records)
    return dict(runs=results)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("34 single-grant flights and their quiet preparations reproduce.")
