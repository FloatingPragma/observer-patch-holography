"""When may an isolated free comparison be moved earlier across primary services?"""

from collections import Counter
import json

import numpy as np

from ....reciprocal_seam.engine import native_inputs
from ...source import RUNS, MANIFEST, digest
from ..free_records.box import cli
from ..common_source.price import pulse
from .spheres import DIGESTS


def contacts(raw, neighbours, back):
    ports, initial = native_inputs(neighbours, back, raw)
    rank = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    events = []
    for i, p in enumerate(ports):
        for slot, j in p:
            if i < j:
                w = int(raw[i, 4 + slot])
                events.append((int(rank[i, slot]), i, j, w & 3, (w >> 2) & 3, w >> 4))
    return sorted(events), initial


def replay(events, initial, reverse=False):
    # Within a rank all contacts are disjoint. No scheduler time is assigned.
    load = initial.copy()
    record = []
    for rank, a, b, x, y, strict in sorted(
        events, key=lambda t: (t[0], -t[1] if reverse else t[1])
    ):
        assert (load[a], load[b]) == (x, y)
        assert strict == int(abs(x - y) == 2)
        if strict:
            load[a] = load[b] = 1
        record.append((rank, a, b, load[a], load[b]))
    return sorted(record), load


def audit(info, mounted):
    level = info["level"]
    path = RUNS / info["archive"]
    assert digest(path) == info["archive_sha256"]
    if mounted:
        m = MANIFEST.parent.parent / f"level{level}" / "manifest.json"
        assert digest(m) == DIGESTS[level - 1]
        assert digest(m.parent / path.name) == digest(path)
    with np.load(path, allow_pickle=False) as data:
        raw = data["primary_rows"]
        events, initial = contacts(raw, data["neighbors"], data["reverse"])
    history, final = replay(events, initial)
    assert (history, final) == replay(events, initial, True)
    assert final == raw[:, 1].tolist()
    future = [[] for _ in initial]
    counts = Counter()
    witnesses = {}
    for (r, i, j, x, y, s), (_, _, _, a, b) in reversed(
        list(zip(events, history, strict=True))
    ):
        later = future[i] + future[j]
        assert all(z[0] > r for z in later)
        if 2 in (a, b):
            key = "outside_release"
        elif a == b == 0:
            key = "vacant_identity"
        elif a == b == 1:
            key = "singles_pending" if later else "singles_done"
        elif not later:
            key = "mixed_done"
        else:
            # Before the first changed guard, neither endpoint can shed
            # the changed load. Only a double at the peer can change the guard.
            doubles = sorted(z for z in later if z[-1] == 2)
            key = "mixed_changes_guard" if doubles else "mixed_changes_load_only"
            next_event = doubles[0] if doubles else min(later)
            witnesses[key] = dict(
                edge=[i, j], rank=r, after=[a, b], future=list(next_event)
            )
        counts[key] += 1
        future[i].append((r, i, j, y))
        future[j].append((r, j, i, x))
    assert sum(counts.values()) == len(events) == info["enrolled_seams"]
    return dict(
        level=level,
        manifest_sha256=DIGESTS[level - 1],
        enrolled=len(events),
        counts=dict(sorted(counts.items())),
        examples=witnesses,
    )


def read(mounted=False):
    r = json.loads((RUNS / "manifest.json").read_text())
    return dict(
        release=r["release"],
        transfer=[pulse(0, i, 0)[0] for i in range(1, 6)],
        levels=[audit(info, mounted) for info in r["runs"] if info["level"] <= 4],
    )


if __name__ == "__main__":
    cli(read, __file__)
