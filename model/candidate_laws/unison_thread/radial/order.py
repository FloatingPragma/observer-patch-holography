"""Trace the causal comparison in the delivered appointment orders."""

import argparse
import json
from pathlib import Path
from hashlib import sha256

import numpy as np

from ...unison_shuttle.current.read import layers
from ...unison_shuttle.cycles.paths import arrangements
from . import sky

HERE = sky.HERE
HOMES = (0, 1279)


def links(info, lab):
    mesh, left, right, *_ = arrangements(info, lab)
    return mesh.pair, [layers(mesh, a, b) for a, b in zip(left, right, strict=True)]


def trace(edges, orders, sites, writes, homes=HOMES):
    n = int(edges.max()) + 1
    T = len(orders)
    selected = np.full(T + 1, -1, dtype=int)
    selected[writes] = sites
    out = np.empty((T + 1, len(homes), 2), dtype="<i4")
    for k, (steps, initial, combine) in enumerate(
        [(range(T + 1), -1, np.maximum), (range(T, -1, -1), T + 1, np.minimum)]
    ):
        level = np.full((n, len(homes)), initial, dtype="<i4")
        for t in steps:
            if t != steps.start:
                order = orders[t - 1] if k == 0 else reversed(orders[t])
                for group in order:
                    i, j = edges[group].T
                    level[i] = level[j] = combine(level[i], level[j])
            level[homes, np.arange(len(homes))] = t
            if selected[t] >= 0:
                out[t, :, k] = level[selected[t]]
    data = out[writes]
    if (
        np.any(np.diff(data, axis=0) < 0)
        or np.any(data[:, :, 0] > writes[:, None])
        or np.any(data[:, :, 1] < writes[:, None])
    ):
        raise ValueError("broken causal path")
    return data


def export(root, dest):
    key = sky.KEYS[root.name]
    info, tape, _, seals = sky.run.receive(key, 0, root)
    if seals[0]["active_sha256"] != seals[1]["active_sha256"]:
        raise ValueError("active copies")
    keep, q, _ = sky.source(info)
    edges, orders = links(info, tape["lab"])
    data = trace(edges, orders, q.argmin(axis=1), keep + 1)
    dest.mkdir(parents=True, exist_ok=True)
    f = dest / (root.name + "_order.npy")
    np.save(f, data, allow_pickle=False)
    pin = dict(
        file=sky.run.booking.digest(f),
        key=key,
        manifest=sky.run.booking.digest(root / "manifest.json"),
        plan=sky.run.booking.digest(HERE / "ORDER_PLAN.md"),
        seals=seals,
        lab=sha256(np.ascontiguousarray(tape["lab"]).view("u1")).hexdigest(),
    )
    f.with_suffix(".json").write_text(json.dumps(pin, indent=1) + "\n")
    print(key, data.shape, pin["file"], flush=True)


def read(panel):
    info, _, _ = sky.read(panel)
    f = HERE / "observed" / (panel + "_order.npy")
    pin = json.loads(f.with_suffix(".json").read_bytes())
    source = json.loads((f.parent / (panel + "_sky.json")).read_bytes())
    if (
        pin["file"] != sky.run.booking.digest(f)
        or pin["key"] != sky.KEYS[panel]
        or pin["plan"] != sky.run.booking.digest(HERE / "ORDER_PLAN.md")
        or pin["manifest"] != source["manifest"]
        or pin["seals"] != source["seals"]
    ):
        raise ValueError("broken binding")
    keep, q, _ = sky.source(info)
    data = np.load(f, allow_pickle=False)
    if data.shape != (len(q), 2, 2) or np.any(np.diff(data, axis=0) < 0):
        raise ValueError("bad order")
    return info, keep + 1, q.argmin(axis=1), data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    export(args.root, args.dest)
