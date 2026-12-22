"""Extract unbroken steps and all home 0 excursions from a sealed delivery."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..beacon import fresh
from ..transit import carriers, surveys

HERE = Path(__file__).parent
PINS = (*surveys.ARCHIVES, (fresh.KEY, fresh.HERE / "fresh_l3"))
SEEDS = tuple(key.split("-")[1].split("/")[0] for key, _ in PINS)


def extract(tags, q):
    if tags.shape != q.shape or np.any((tags >= 0) != (q != 0)):
        raise ValueError("invalid visit labels")
    parent = np.full(q.shape, -1, dtype="<i2")
    last = {}
    trips = []
    previous = {}
    for t, row in enumerate(tags):
        current = {}
        for home in np.flatnonzero(row >= 0).tolist():
            k = int(row[home])
            assert k not in current
            current[k] = home
            if k in previous:
                i = previous[k]
                assert q[t, home] == q[t - 1, i]
                parent[t, home] = i
            if home == 0:
                if k in last and t > last[k] + 1:
                    start = last[k]
                    path = tags[start : t + 1] == k
                    if not np.all(path.sum(1) == 1):
                        raise ValueError("interrupted return")
                    homes = path.argmax(1).tolist()
                    assert not any(h == 0 for h in homes[1:-1])
                    trips.append(dict(start=start + 1, sign=int(q[t, 0]), homes=homes))
                last[k] = t
        previous = current
    return parent, sorted(trips, key=lambda v: v["start"])


def record(parent, q, excursions, manifest):
    assert q.dtype == np.int8 and parent.dtype == np.dtype("<i2")
    t, j = np.nonzero(parent >= 0)
    i = parent[t, j]
    assert np.all(t > 0) and not np.any(q[-1])
    assert np.all(q[t, j] != 0) and np.array_equal(q[t, j], q[t - 1, i])
    return dict(
        manifest=manifest,
        closes=len(q),
        parent=sha256(parent.tobytes()).hexdigest(),
        charge=sha256(q.tobytes()).hexdigest(),
        steps=len(i),
        moves=int(np.sum(i != j)),
        excursions=excursions,
    )


def load(seed):
    data = json.loads((HERE / "survey.json").read_bytes())["histories"][seed]
    with np.load(HERE / (seed + ".npz"), allow_pickle=False) as arrays:
        parent, q = arrays["parent"], arrays["charge"]
    assert record(parent, q, data["excursions"], data["manifest"]) == data
    return parent, q, data["excursions"]


def run(roots, out):
    data = {}
    for root, (key, pin), seed in zip(roots, PINS, SEEDS, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        assert digest == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        tags, q, _ = carriers.complete_tracks(info, tape, info["passes"])
        q = q.astype(np.int8)
        parent, trips = extract(tags, q)
        data[seed] = record(parent, q, trips, digest)
        np.savez_compressed(out / (seed + ".npz"), parent=parent, charge=q)
        print(seed, len(trips), data[seed]["steps"], file=sys.stderr, flush=True)
        del tape, info, tags, q, parent
    return dict(
        plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(), histories=data
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[2:])), Path(sys.argv[1])), indent=1))
