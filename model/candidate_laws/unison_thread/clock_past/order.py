"""Test exact angular order on real closes and the subset with hand readings."""

from pathlib import Path
from math import asin
import json
import sys
from hashlib import sha256
import numpy as np
from ...chime import sphere
from ...unison_loom import reader
from ..law import trigger
from ..one_write import ordinary, read, travel
from ..ring_scale import settle
from ..radial.order import links
from . import pack
from .pack import A, B, HERE, digest

MODES = ("versions", "contacts", "opening")


def earliest(info, lab):
    mesh = reader.layout(info)
    a, b = mesh.pair.T
    n = mesh.n
    layers = []
    for row in lab:
        level = []
        pos = np.zeros(n, int)
        while (pos < 3).any():
            peer = np.where(pos < 3, row[np.arange(n), np.minimum(pos, 2)], -1)
            edges = np.flatnonzero((peer[a] == b) & (peer[b] == a))
            if not len(edges):
                raise ValueError("invalid appointments")
            pos[mesh.pair[edges].ravel()] += 1
            level.append(edges)
        layers.append(level)
    return mesh.pair, layers


def sweep(info, schedule, mode):
    if mode not in MODES:
        raise ValueError("unknown order")
    edge, layers = schedule
    near = np.array(info["neighbors"])
    count = len(layers)
    out = np.empty((2, count, len(near)), dtype=np.int16)
    for way in (0, 1):
        combine, initial = (np.maximum, 0) if way == 0 else (np.minimum, count + 1)
        v = np.full(len(near), initial, dtype=np.int16)
        for k in range(count):
            t = count - k - 1 if way else k
            if way:
                v[A] = t + 1
                out[way, t] = v
            if not way and mode != "contacts":
                v = combine(v, combine.reduce(v[near], axis=1))
            if mode != "versions":
                for ids in reversed(layers[t]) if way else layers[t]:
                    i, j = edge[ids].T
                    v[i] = v[j] = combine(v[i], v[j])
            if way and mode != "contacts":
                v = combine(v, combine.reduce(v[near], axis=1))
            if not way:
                v[A] = t + 1
                out[way, t] = v
    return out


def export(root, dest):
    src = settle.ORIGINAL / "large.json"
    if digest(root / "manifest.json") != digest(src):
        raise ValueError("wrong archive")
    row = json.loads(src.read_text())["cases"][settle.KEY]
    sample = ordinary.load(root, settle.KEY, row)
    info, tape, sign, sa = read.delivered(sample, A)
    header, other, y, sb = read.delivered(sample, B)
    if (
        info != header
        or [sa, sb] != json.loads((HERE / "source.json").read_text())["receivers"]
    ):
        raise ValueError("wrong history")
    np.testing.assert_array_equal(sign, y)
    lab = tape["lab"]
    np.testing.assert_array_equal(lab, other["lab"])
    w = sphere._codes(info).reshape(len(info["faces"]), -1, 3).transpose(1, 0, 2)
    np.testing.assert_array_equal(trigger(w), sign != 0)
    x = links(info, lab)
    z = earliest(header, other["lab"])
    sweep_ids = {}
    for name in MODES:
        early = sweep(header, z, name)
        np.testing.assert_array_equal(early, sweep(info, x, name))
        sweep_ids[name] = sha256(early.tobytes()).hexdigest()
    dest.mkdir(exist_ok=False, parents=True)
    path = dest / "order.npz"
    np.savez_compressed(path, labels=lab.astype("<i2"), sign=sign, words=w)
    (dest / "order_source.json").write_text(
        json.dumps(
            dict(
                seals=[sa, sb],
                source=digest(src),
                sweep=sweep_ids,
                plan=digest(HERE / "ORDER_PLAN.md"),
                file=digest(path),
            ),
            indent=1,
        )
        + "\n"
    )


def packet():
    info, prefix, _ = pack.load()
    meta = json.loads((HERE / "order_source.json").read_text())
    path = HERE / "order.npz"
    if (
        meta["file"] != digest(path)
        or meta["plan"] != digest(HERE / "ORDER_PLAN.md")
        or meta["source"] != digest(settle.ORIGINAL / "large.json")
    ):
        raise ValueError("unmatched delivery")
    with np.load(path) as f:
        data = dict(f)
    for key in data:
        np.testing.assert_array_equal(data[key][: pack.LIMIT], prefix[key])
    np.testing.assert_array_equal(trigger(data["words"]), data["sign"] != 0)
    return info, data, meta


def distances(info):
    # The centre axis separates the two full triangles from below.
    faces = info["faces"]
    tri = travel.geometry.chart(faces).xyz[np.array(faces)]
    unit = tri.sum(axis=1)
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    axes = unit[A] - unit
    axes /= np.maximum(1e-10, np.linalg.norm(axes, axis=1, keepdims=True))
    left = np.min(axes @ tri[A].T, axis=1)
    right = -np.max(np.einsum("ij,ikj->ik", axes, tri), axis=1)
    lower = np.maximum(np.where((left > 0) & (right > 0), left + right, 0) - 1e-8, 0)
    # Enclose each patch in a spherical cap of radius below pi/2.
    radii = np.arccos(np.clip((unit[:, None] * tri).sum(2).min(1), -1, 1))
    if np.max(radii) >= np.pi / 2:
        raise ValueError("wide cap")
    angle = np.arccos(np.clip(unit @ unit[A], -1, 1))
    upper = 2 * np.sin(np.minimum(np.pi, angle + radii[A] + radii) / 2)
    least = np.min(tri @ tri[A].T, axis=(1, 2))
    upper = np.where(least > 0, np.minimum(upper, np.sqrt(2 - 2 * least)), upper)
    return lower, np.minimum(2.0, upper + 1e-8)


def search(sign, past, future, ranges, require_signs):
    size, n = sign.shape
    low, high = ranges
    eligible = sign != 0 if require_signs else np.ones_like(sign, bool)
    possible = np.arange(1, size + 1) * eligible[:, A]
    last = np.r_[0, np.maximum.accumulate(possible)]
    nxt = np.r_[
        0,
        np.minimum.accumulate(np.where(possible, possible, size + 1)[::-1])[::-1],
        size + 1,
    ]
    best = -3.0
    result = None
    for t in range(size):
        p = last[past[t]]
        q = nxt[future[t]]
        good = (
            eligible[t]
            & (p > 0)
            & (p < t + 1)
            & (q > t + 1)
            & (q <= size)
            & (low > best)
        )
        if not good.any():
            continue
        # For fixed B the narrowest bracketing pair at A leaves the most
        # choices for C. Sharing its origin label is only a search filter.
        by = np.unique(p[good] * (size + 2) + q[good])
        for code in by:
            i, j = map(int, divmod(code, size + 2))
            mask = good & (p == i) & (q == j)
            b = int(np.argmax(np.where(mask, low, -4)))
            other = eligible[t] & (past[t] < i) & (future[t] > j)
            if not other.any():
                continue
            c = int(np.argmin(np.where(other, high, 4)))
            diff = float(low[b] - high[c])
            if diff > best:
                best = diff

                def event(r, h):
                    return [int(r), int(h), int(sign[r - 1, h])]

                result = dict(
                    chain=[event(i, A), event(t + 1, b), event(j, A)],
                    outside=event(t + 1, c),
                    bracket_b=[int(past[t, b]), int(future[t, b])],
                    bracket_c=[int(past[t, c]), int(future[t, c])],
                    lower=float(low[b]),
                    upper=float(high[c]),
                    gap=diff,
                    gap_rad=2 * (asin(low[b] / 2) - asin(high[c] / 2)),
                )
    return result


def report():
    info, data, meta = packet()
    graph = earliest(info, data["labels"])
    ranges = distances(info)
    res = {}
    for mode in MODES:
        x = sweep(info, graph, mode)
        if sha256(x.tobytes()).hexdigest() != meta["sweep"][mode]:
            raise ValueError("changed bounds")
        res[mode] = {
            k: search(data["sign"], *x, ranges, k == "signs") for k in ("signs", "all")
        }
    return res


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
