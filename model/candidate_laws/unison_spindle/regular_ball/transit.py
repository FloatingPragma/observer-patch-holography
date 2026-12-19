"""Check clock budgets on each energy history with arbitrary station epochs."""

import argparse
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np

from ...chime import sphere
from ...unison_loom import moment_map, reader
from ..causal_clock import placement, records
from ..dipole_clock import pair
from ..wall_clock import replication, timing
from . import drive, loop


UNIT = 10**7


def geometry(info):
    m = reader.layout(info)
    x = moment_map.bearings(info)
    a, b = m.pair.T
    length = np.linalg.norm(x[a] - x[b], axis=1)
    lower = np.floor(length * UNIT).astype(int)
    with ctx.workprec(192):
        dot = pair.exact(info["faces"])
        for distance, i, j in zip(lower, a, b, strict=True):
            chord = (2 - 2 * dot(int(i), int(j))).sqrt()
            if not arb(int(distance)) < chord * UNIT < arb(int(distance) + 1):
                raise ArithmeticError("uncertified chord")
    return info["faces"], m.pair, length, lower


def verify(cycle, early, mesh, cost):
    # A separate integer pass through the earliest legal layers.
    # Entry and exit must match the selected home even for zero-cost moves.
    result = []
    last = cycle[-1][1]
    for a, b, t, w in cycle:
        if a != last or not 0 < t <= len(cost):
            raise ValueError("broken cycle")
        path = {a: (0, [])}
        for stage in early:
            for e in stage:
                i, j = mesh.pair[e]
                if i in path or j in path:
                    d, p = max(path.get(i, (-1, [])), path.get(j, (-1, [])))
                    path[i] = path[j] = (d + int(cost[t - 1, e]), p + [int(e)])
        length, edges = path[b]
        if not length < w * UNIT < length + len(edges) + 1:
            raise ArithmeticError("bad chord sum")
        result.append(dict(start=a, end=b, write=t, edges=edges, length=length))
        last = b
    return result


def check(info, geo):
    faces, pairs, chord, low = geo
    mesh = reader.layout(info)
    if faces != info["faces"] or not np.array_equal(pairs, mesh.pair):
        raise ValueError("different addresses")
    tab = records.words(info, mesh)
    moved = ((tab[:, :, 0] + tab[:, :, 1]) % 2 == 1) & (tab[:, :, 0] != tab[:, :, 2])
    high = (
        sphere._codes(info)
        .reshape(mesh.n, -1, 3)
        .astype(int)[mesh.pair[:, 1], :, mesh.slot[:, 1]]
        .T
    )
    np.testing.assert_array_equal(
        moved, ((high // 27 + high // 9 % 3) % 2 == 1) & (high // 27 != high // 3 % 3)
    )
    early = timing.layers(info, mesh)["early"]
    out = {}
    for name, mask in (("hand", moved), ("all", np.ones_like(moved[:1]))):
        result = placement.interval(mesh, mask * chord)
        cert = verify(result["cycle"], early, mesh, mask * low)
        lower = sum(s["length"] for s in cert) / (UNIT * len(cert))
        out[name] = dict(limit=result["minimum_speed"], lower=lower, cycle=cert)
    return out


def receipts(root):
    for panel, key, info, _ in loop.receipts():
        yield panel, key, info
    for args in replication.tasks(root):
        key, _, info, *_ = replication.deliveries(args)
        yield args[0].name, key, info


def run(root):
    geo = None
    rows = {}
    for panel, key, info in receipts(root):
        if geo is None:
            geo = geometry(info)
        rows[key] = dict(panel=panel, **check(info, geo))
        print(key, rows[key]["hand"]["lower"], rows[key]["all"]["lower"], flush=True)
    if len(rows) != 136:
        raise ValueError("missing history")
    return dict(scale=UNIT, cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    output = run(parser.parse_args().root)
    (drive.HERE / "transit.json").write_text(
        json.dumps(output, indent=1, allow_nan=False) + "\n"
    )
