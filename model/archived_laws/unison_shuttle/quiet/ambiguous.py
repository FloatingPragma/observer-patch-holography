"""Every quiet cancellation with two legal arcs in the recorded order."""

import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import read
from .. import records, response
from ..relay import loops, prepare

ROOTS = {"quiet": read.ROOT, "pilot": records.ROOT}


def legal(path, r, t, slots, x, edge, words, sign):
    """Reconstruct the preloads for a hypothesized arc. Do not use ring words."""
    flow = {}
    for i, j in zip(path, path[1:]):
        flow[i, j] = -1
        flow[j, i] = 1
    prior = {}
    for i in r:
        u = int(x[i])
        for j in slots[i]:
            prior[i, j] = u
            u += flow.get((i, j), 0)
            if not 0 <= u <= 2:
                return None
        assert u == 1
    change = []
    for (i, j), u in prior.items():
        v = prior[j, i] if j in r else int(words[j, t, slots[j].index(i)] // 27)
        gain = flow.get((i, j), 0)
        if abs(u - v + 2 * gain) > 1:
            return None
        if j not in r and (u + v) % 2:
            e = edge[min(i, j), max(i, j)]
            if (sign[e] == (i < j)) != (u > v):
                change.append(e)
    return sorted(change)


def launches(info, tape):
    start, end, current, mesh = response.observed(info, tape)
    words = records.sphere._codes(info).reshape(mesh.n, -1, 3)
    edge = {tuple(x): i for i, x in enumerate(mesh.pair.tolist())}
    count = 0
    kept = []
    for k in range(mesh.corners):
        r = [a for a, _ in prepare.face(info, k)]
        x = start[:, r]
        choices = (
            ((x == 0).sum(1) == 1) & ((x == 2).sum(1) == 1) & (end[:, r] == 1).all(1)
        )
        choices[0] = False
        if not choices.any():
            continue
        cross = np.isin(mesh.pair, r).sum(1) == 1
        for t in np.flatnonzero(choices & ~(current[:, cross] != 0).any(1)).tolist():
            count += 1
            slots = tape["lab"][t].tolist()
            sign = tape["lo"][t] > tape["hi"][t]
            paths = []
            for step in (1, -1):
                i = int(x[t].argmax())
                p = [r[i]]
                while x[t, i] != 0:
                    i = (i + step) % len(r)
                    p.append(r[i])
                flips = legal(p, r, t, slots, start[t], edge, words, sign)
                if flips is not None:
                    paths.append(dict(path=p, border_flips=flips))
            assert paths
            if len(paths) == 2:
                kept.append(dict(write=t + 1, corner=k, ring=r, paths=paths))
    return count, sorted(kept, key=lambda z: (z["write"], z["corner"]))


def analyze(job):
    group, name, pin = job
    info, tape, _, _ = records.receive(ROOTS[group], name, pin)
    count, selected = launches(info, tape)
    rows = []
    for r in selected:
        h = min(20, info["passes"] - r["write"])
        row = dict(launch=r, horizon=h)
        if h:
            _, panel = loops.analyze((name, r, r["write"] + 1, info, tape), horizon=h)
            for v in panel.values():
                v["next"] = v.pop("before")
            row.update(panel)
        y = read.truth(info, tape, r)
        a, b = [len(p["path"]) - 1 for p in r["paths"]]
        u, v = (a, b) if y == "a" else (b, a)
        row.update(truth=y, length=u, other=v)
        rows.append(row)
    return group, name, dict(writes=info["passes"], candidates=count, rows=rows)


def run():
    jobs = []
    result = {}
    for k, root in ROOTS.items():
        manifest = root / "manifest.json"
        result[k] = dict(manifest=records.booking.digest(manifest), cases={})
        for name, pin in json.loads(manifest.read_bytes())["cases"].items():
            if name.startswith("shuttle/") and name.endswith("/quiet"):
                jobs.append((k, name, pin))
    with ProcessPoolExecutor(max_workers=3) as p:
        for group, name, row in p.map(analyze, jobs):
            result[group]["cases"][name] = row
    return result


if __name__ == "__main__":
    result = run()
    (read.HERE / "ambiguous.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for k, rows in result.items():
        for name, d in rows["cases"].items():
            print(k, name, d["writes"], d["candidates"], len(d["rows"]))
