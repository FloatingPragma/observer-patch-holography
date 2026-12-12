"""Reconstruct actual service routes and withhold the middle tag at observer 0 only."""

from collections import deque
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.waist_test import (
    heldout_geometry as tour,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.thermal_scale import mounted

HERE = Path(__file__).resolve().parent


def leg(successors, start, target, blocked=None):
    todo = deque([[start]])
    seen = {start}
    while todo:
        path = todo.popleft()
        owner, version = path[-1]
        if owner == target:
            return path
        if owner == blocked:
            continue
        for nxt in sorted(successors.get((owner, version), ())):
            assert nxt[1] == version + 1
            if nxt not in seen:
                seen.add(nxt)
                todo.append(path + [nxt])
    return None


def routes(home, others, successors):
    result = []
    for a, b in permutations(others, 2):
        out = leg(successors, (home, 0), a)
        assert out == [(home, 0), (a, 1)]
        paths = []
        for mask in (None, home):
            middle = leg(successors, out[-1], b, mask)
            back = leg(successors, middle[-1], home) if middle else None
            paths.append(dict(middle=middle, return_path=back))
        result.append(dict(first=a, second=b, ordinary=paths[0], withheld=paths[1]))
    return result


def replay(run):
    raw = (run / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == mounted.MANIFEST
    manifest = json.loads(raw)
    folder = tour.RUNS / mounted.RUN
    journal = json.loads((folder / "level202-central.json").read_bytes())
    for name, digest in journal["inputs_sha256"].items():
        if name in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8"):
            assert (
                manifest["files"][f"{mounted.RUN}/material/{name}"]["sha256"] == digest
            )
    home = int(journal["observer_native_address"]) - int(journal["key_offset_base"])
    archived = tour.central_reads(
        folder / journal["journal"], journal, max_version=tour.STOP
    )
    reader = tour.level202_rows(run / "material", journal)

    def row(owner):
        return reader(np.uint64(owner))

    neighbors = tour.enrolled_graph(row)
    readings, successors, count, _ = tour.relay(
        home, tour.inventory(home, neighbors), row, neighbors, lambda a, b: 0
    )
    assert readings == archived
    direct, pairs = tour.closed_paths(home, successors)
    digest = tour.transcript_digest(readings, direct, pairs)
    shell = json.loads((HERE.parents[1] / "beacon_area/results.json").read_bytes())
    assert digest == shell["matched_echo_transcript_sha256"]
    others = sorted(neighbors(home).values())
    assert len(others) == 3
    for a, b in permutations(others, 2):
        assert b not in neighbors(a).values()
        assert set(neighbors(a).values()) & set(neighbors(b).values()) == {home}
    records = routes(home, others, successors)
    for r in records:
        a, b = r["first"], r["second"]
        assert r["ordinary"] == dict(
            middle=[(a, 1), (home, 2), (b, 3)], return_path=[(b, 3), (home, 4)]
        )
    # Every outgoing record of each event needed to repeat the path comparison.
    # Encode a row as version, owner, followed by recipients one version later.
    # The final acknowledgement can be relayed normally.
    reached = {(home, 0)}
    front = {(home, 0)}
    while front:
        front = {nxt for p in front for nxt in successors.get(p, ())} - reached
        reached.update(front)
    rows = []
    for owner, v in sorted(reached, key=lambda p: (p[1], p[0])):
        targets = sorted(set(successors.get((owner, v), ())))
        assert all(j == v + 1 for i, j in targets)
        if targets:
            rows.append(" ".join(map(str, [v, owner, *[i for i, j in targets]])))
    return dict(
        release=manifest["release"],
        manifest_sha256=mounted.MANIFEST,
        journal_sha256=journal["journal_file_sha256"],
        rows_sha256=journal["inputs_sha256"]["rows.u8"],
        transcript_sha256=digest,
        observer=home,
        tip=tour.STOP,
        receipts=len(archived),
        events=count,
        neighbors={i: sorted(neighbors(i).values()) for i in [home, *others]},
        routes=records,
        successor_rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
