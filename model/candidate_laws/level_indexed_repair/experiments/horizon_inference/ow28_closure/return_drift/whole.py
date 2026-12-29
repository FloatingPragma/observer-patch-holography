"""Reacquire all held whole-sphere radar endpoints and report conservative delay drops."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RADAR = HERE.parents[2] / "particle_identification/propagation/ordinary_front/radar"
RIG = run_path(str(RADAR / "acquire.py"))
PLAN = "2b22fe960e2f21e758acb5c2f583c70deef85005750aaf39496ad5bf86741550"


def panel(level):
    from screen import Screen

    original = RIG["prepare"](level, placement=1, seed=1477, stock=4)
    screen = Screen(level)
    faces = 20 * 4**level
    assert original.names == list(range(faces)) and original.sink == 2 * faces
    assert screen.across.shape == (faces, 3)
    for lane in (0, 1):
        neighbours = 2 * screen.across + (1 - lane)
        expected = np.where(original.active[neighbours], neighbours, original.sink)
        assert np.array_equal(original.near[lane : original.sink : 2], expected)
    assert np.all(original.stock[original.active] == 4) and not np.any(
        original.stock[~original.active]
    )
    baseline = RIG["Settlement"](original).advance()
    source = original.sources[0]
    bit = int(original.mask[source])
    assert bit == 1 and source % 2 == 0 and baseline.settled
    depth = RIG["distances"](original, source)
    assert set(depth) == set(map(int, np.flatnonzero(original.active)))
    odd = {u: d for u, d in depth.items() if u % 2}
    assert all(d % 2 == 1 for d in odd.values())
    far = max(odd.values())
    name = RIG["name"]
    rows = {}
    for dist in dict.fromkeys([5, far]):
        choices = [u for u, d in odd.items() if d == dist]
        if not choices:
            continue
        target = min(choices, key=lambda u: name(original, u))
        mesh, ids = RIG["listen_at"](original, source, target)
        shots = {}
        for arm, remove in (("marked", 0), ("erased", bit)):
            masks = mesh.mask.copy()
            masks[0] &= 255 - remove
            shots[arm] = RIG["capture"](
                replace(mesh, mask=masks), ids, original, baseline, remove
            )
        for site in ("S", "T"):
            first, second = [
                shots[arm]["endpoints"][site] for arm in ("marked", "erased")
            ]
            assert all(
                first[k] == second[k]
                for k in ("name", "ports", "slots", "service", "peer")
            )
            assert first["words"] != second["words"]
        rows[f"L{level}/depth-{dist}"] = dict(bit=bit, depth=dist, shots=shots)
    # Verify each active journal on both captures through the original settlement;
    # the digest binds record lengths as well as the contents of the baseline.
    check = sha256()
    for h in map(int, np.flatnonzero(original.active)):
        words = baseline.words(h).tobytes()
        check.update(len(words).to_bytes(8, "big"))
        check.update(words)
    meta = dict(
        faces=faces,
        registers=original.sink,
        working=int(original.active.sum()),
        reachable=len(depth),
        source=name(original, source),
        depthFiveCandidates=sum(d == 5 for d in odd.values()),
        maxOddDepth=far,
        farCandidates=sum(d == far for d in odd.values()),
        issues=int(baseline.debit.sum()),
        receipts=int(baseline.credit.sum()),
        collected=int(baseline.stock[-1]),
        baselineBooksSHA256=check.hexdigest(),
    )
    assert meta["issues"] - meta["receipts"] == meta["collected"]
    return meta, rows


def summaries(rows):
    analysis = run_path(str(HERE / "read.py"))
    match, drop = analysis["match"], analysis["drop"]
    for key, row in rows.items():
        full = match(row["shots"]["marked"]["endpoints"])
        assert full == match(row["shots"]["erased"]["endpoints"])
        late = full[len(full) // 2 :]

        def value(trips, same):
            result = drop(trips, same)
            return None if result is None else result["minimum_delay_drop"]

        print(
            key,
            "exact",
            len(full),
            "all / same",
            value(full, False),
            value(full, True),
            "late",
            len(late),
            "all / same",
            value(late, False),
            value(late, True),
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    assert sha256((HERE / "WHOLE_PLAN.md").read_bytes()).hexdigest() == PLAN
    data = dict(plan=PLAN, placement=1, seed=1477, stock=4, levels={}, rows={})
    for level in range(4):
        meta, rows = panel(level)
        data["levels"][str(level)] = meta
        data["rows"].update(rows)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "whole-books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    summaries(data["rows"])
