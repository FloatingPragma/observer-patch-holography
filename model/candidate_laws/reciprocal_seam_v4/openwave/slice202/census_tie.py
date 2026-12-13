"""Inspect the only cross-slot tie in the pinned whole-version comparison."""

import argparse
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import census_slots as s
else:
    import census_slots as s


def inspect(root):
    # Offsets read from the old forecast's predecessor union, after pinning.
    ids = np.array([1396910885, 1396910890, 1396910893], dtype=np.uint64)
    r, path = s.f.receipt(root, False)
    previous = []
    current = []
    for k, v, c in s.f.blocks(path, r["origin_count"]):
        for level, rows in ((s.f.DEPTH, previous), (s.f.DEPTH + 1, current)):
            take = v == level
            rows.append(np.column_stack([k[take], c[take].astype(np.uint64)]))
    forecast = json.loads((s.f.HERE / "census_slots.json").read_bytes())
    origins = np.vstack(current)
    s.check(forecast, origins)
    older = dict(np.vstack(previous).tolist())
    a, b, origin = map(int, ids)
    candidates = [older[a] // 4, older[b] // 4]
    j = origins[:, 0].searchsorted(origin)
    s.f.require(origins[j, 0] == origin, "missing origin")
    slot, load = divmod(int(origins[j, 1]), 4)
    s.f.require(
        candidates == [2, 1] and slot == min(candidates) and load == 2, "tie mismatch"
    )
    origins[j, 1] = 4 * max(candidates) + load
    alt = s.signature(origins)
    s.f.require(
        alt != forecast["entire_next_version"]
        and alt["loads"] == forecast["entire_next_version"]["loads"],
        "ineffective control",
    )
    return dict(
        journal_sha256=r["journal_file_sha256"],
        predecessor_slots={a: candidates[0], b: candidates[1]},
        origin=origin,
        observed_slot=slot,
        home_load=load,
        highest_slot_control=alt,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    print(json.dumps(inspect(parser.parse_args().run), indent=2))
