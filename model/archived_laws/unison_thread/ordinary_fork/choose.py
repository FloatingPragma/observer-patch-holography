"""Decide by visit words and chart, then inspect offer directions."""

import json
from pathlib import Path
import sys

import numpy as np
from .run import HERE, BOOK, KEY
from ..passage import settle
from ..one_write import ordinary, read
from ...chime import sphere
from ...unison_loom.reader import layout


def load(root, alt=False, observer=0):
    name = "next" if alt == "next" else ("alt" if alt else "ordinary")
    path = root / "manifest.json"
    if path.read_bytes() != (HERE / (name + ".json")).read_bytes():
        raise ValueError("different archive")
    meta = json.loads(path.read_bytes())
    if any(meta[k] != x for k, x in settle.pin(BOOK).items()):
        raise ValueError("wrong plan")
    if alt and meta["choice"] != settle.digest(
        HERE / ("choice_next.json" if name == "next" else "choice.json")
    ):
        raise ValueError("wrong intervention")
    k = KEY + ("-" + name if alt else "")
    sample = ordinary.load(root, k, meta["cases"][k])
    return read.delivered(sample, observer)


def snapshot(info, lab):
    n = len(info["faces"])
    w = sphere._codes(info).reshape(n, -1, 3).transpose(1, 0, 2).astype(int)
    a, b, x, y = (w // k % 3 for k in (27, 9, 3, 1))
    if not np.array_equal(a[:, :, 1:], x[:, :, :-1]):
        raise ValueError("broken slots")
    if not np.array_equal(a[1:, :, 0], x[:-1, :, -1]):
        raise ValueError("broken writes")
    if not np.array_equal(a + b, x + y) or np.max(abs(x - y)) > 1:
        raise ValueError("split")
    return w, a, x - a


def rings(info):
    mesh = layout(info)
    ring = {}
    for homes, ids, rev in mesh.rings:
        for c, e, r in zip(homes, ids, rev, strict=True):
            row = np.where(r, mesh.pair[e, 1], mesh.pair[e, 0])
            ring[int(c)] = list(map(int, row))
    return [ring[c] for c in range(mesh.corners)]


def directed(route, slots):
    return all(
        slots[j][i] < slots[j][k] for i, j, k in zip(route, route[1:], route[2:])
    )


def witness(r, slots, old, gain, peers):
    transfers = [
        (i, j, int(old[i, slots[i][j]]) - 1)
        for i, j in zip(r, r[1:] + r[:1], strict=True)
        if gain[i, slots[i][j]]
    ]
    m = len(transfers)
    if not m:
        return
    for start in range(len(r)):
        loop = r[start:] + r[:start] + [r[start]]
        first = loop[: m + 1]
        second = loop[m:][::-1]
        if not directed(first, slots) or not directed(second, slots):
            continue
        i, j = first[:2]
        q = int(old[i, slots[i][j]]) - 1
        if not q:
            continue
        if not all(
            old[i, slots[i][j]] == 1 + q
            and old[j, slots[j][i]] == 1
            and gain[i, slots[i][j]] == -q
            for i, j in zip(first, first[1:])
        ):
            continue
        # Enforce complement by adding q to each sender's recorded gain.
        updated = {i: gain[i].copy() for i in r}
        for i, j in zip(loop, loop[1:]):
            updated[i][slots[i][j]] += q
            updated[j][slots[j][i]] -= q
        before = {i: old[i, 0] + np.r_[0, np.cumsum(updated[i])[:2]] for i in r}
        if not all(
            before[i][slots[i][j]] == 1 + q and before[j][slots[j][i]] == 1
            for i, j in zip(second, second[1:])
        ):
            continue
        if m == len(r) and slots[first[0]][first[-2]] <= slots[first[0]][first[1]]:
            continue
        if m < len(r):
            # At the first differing source slot both arms carry q.
            # At the last differing destination slot both have q back.
            u, v = first[0], first[-1]
            k = min(slots[u][first[1]], slots[u][second[1]])
            z = max(slots[v][first[-2]], slots[v][second[-2]])
            if old[u, k] != 1 + q or old[v, z] + gain[v, z] != 1 + q:
                continue
        # Check all second-arm splits including off-ring neighbours.
        targets = []
        valid = True
        for i in r:
            for j, s in slots[i].items():
                if i > j and j in r:
                    continue
                p = slots[j][i]
                x = before[i][s] + updated[i][s]
                y = before.get(j, old[j])[p] - updated[i][s]
                if not 0 <= x <= 2 or not 0 <= y <= 2 or abs(x - y) > 1:
                    valid = False
                if x != y:
                    targets.append((min(i, j), max(i, j), bool((x > y) == (i < j))))
        if valid:
            det = min(j for i in r for j in peers[i] if j not in r)
            yield dict(
                route=first, other=second, q=q, detector=det, targets=sorted(targets)
            )


def select(info, lab, skip_first=False):
    _, old, gain = snapshot(info, lab)
    chart = rings(info)
    for k, visit in enumerate(lab):
        if skip_first and not k:
            continue
        slots = [{int(j): s for s, j in enumerate(seq)} for seq in visit]
        for c, r in enumerate(chart):
            trials = [
                v
                for seq in (r, r[::-1])
                for v in witness(seq, slots, old[k], gain[k], info["neighbors"])
            ]
            if trials:
                return dict(
                    write=k + 1,
                    corner=c,
                    ring=r,
                    **min(trials, key=lambda x: x["route"]),
                )


def decide(root, skip_first=False):
    info, tape, _, seal = load(root)
    choice = select(info, tape["lab"], skip_first)
    if choice:
        e = {tuple(p): i for i, p in enumerate(layout(info).pair)}
        t = choice["write"]
        order = tape["lo"][t - 1] > tape["hi"][t - 1]
        choice["swaps"] = [
            [t, i, j] for i, j, want in choice.pop("targets") if order[e[i, j]] != want
        ]
    return dict(
        plan=settle.digest(HERE / "NEXT_PLAN.md" if skip_first else BOOK[1]),
        archive=settle.digest(root / "manifest.json"),
        seal=seal,
        selected=choice,
    )


if __name__ == "__main__":
    print(json.dumps(decide(Path(sys.argv[1]), sys.argv[2:] == ["next"]), indent=1))
