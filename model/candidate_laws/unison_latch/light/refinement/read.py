"""First changes in genuine delivered loop and closing records, including misses."""

from collections import Counter
import json

import numpy as np

from ....chime import sphere
from ....unison_loom import reader
from ....unison_reply import front, packet
from ..read import LEVELS
from . import acquire, chart, later

OUT = acquire.HERE / "read.json"


def words(info):
    n = len(info["faces"])
    return sphere._codes(info).reshape(n, -1, 3).transpose(1, 0, 2).astype(int)


def first_change(mask):
    changed = np.flatnonzero(mask.reshape(len(mask), -1).any(axis=1))
    return int(changed[0] + 1) if len(changed) else None


def hits(trace, tol):
    """One-based write. Zero codes a censored reading."""
    active = trace > tol
    return np.where(active.any(axis=0), 1 + active.argmax(axis=0), 0)


def match(ref, trial, e, sign, w=0):
    i, t, h = ref
    j, u, g = trial
    for key in ("level", "neighbors", "faces", "partners", "initial_loads", "ballots"):
        if i[key] != j[key]:
            raise ValueError("different setup")
    n = min(len(h), len(g))
    if n < 6:
        raise ValueError("short active window")
    # Compare the actual received intervention, including all untouched offers.
    at = max(w - 1, 0)
    pair = np.stack([t[k][at] for k in ("lo", "hi")])
    if w:
        pair[:, e] = pair[::-1, e].copy()
    else:
        pair[:, e] += sign * acquire.SHIFT
    np.testing.assert_allclose(
        pair, np.stack([u[k][at] for k in ("lo", "hi")]), atol=1e-14, rtol=0
    )
    np.testing.assert_array_equal(h[:at], g[:at])
    for key in t:
        np.testing.assert_array_equal(t[key][:at], u[key][:at])
    mesh = reader.layout(i)
    a, b = words(i)[:n], words(j)[:n]
    diff = front._gains(mesh, a, t["lab"][:n]) != front._gains(mesh, b, u["lab"][:n])
    change = dict(
        sign=first_change(h[:n] != g[:n]),
        order=first_change(t["lab"][:n] != u["lab"][:n]),
        gain=first_change(diff),
        words=first_change(a != b),
        different_stop=len(g) != len(h),
    )
    close = np.abs(t["close"][:n] - u["close"][:n])
    loop = np.abs(t["rate"][:n] - u["rate"][:n]).max(axis=2)
    return loop, close, diff, change


def reading(delta, r):
    trace = delta[:, r]
    return dict(
        first=[int(hits(trace, x)) for x in LEVELS],
        raw=first_change(trace != 0),
        shifts=trace[: min(len(trace), 8)].tolist(),
    )


def count(observed, goal, mask, n):
    include = mask & (goal <= n)
    return Counter(
        right=int(np.sum(include & (observed == goal))),
        early=int(np.sum(include & (observed > 0) & (observed < goal))),
        late=int(np.sum(include & (observed > goal))),
        missing=int(np.sum(include & (observed == 0))),
        short=int(np.sum(mask & (goal > n))),
    )


def structural(m):
    out = {}
    for a, b in [("vertex", "ring"), ("seam", "graph")]:
        x, n = np.unique(m[a] - m[b], return_counts=True)
        out[a] = {str(j): int(k) for j, k in zip(x, n)}
    return out


def scan(phase, refs):
    rows = []
    totals = [{} for _ in LEVELS]
    writes = 0
    m = None
    base = None
    for (seed, e, sign), _, trial in acquire.load(phase):
        i, t, h = trial
        writes += len(h)
        if m is None:
            m = chart.maps(i)
            if phase == "point":
                theta = chart.point_angles(i)
                m["point"] = np.ceil(
                    2 * np.arcsin(0.98 * np.sin(theta / 2)) / 0.535
                ).astype(int)
        if e < 0:
            refs[seed] = base = trial
            continue
        loop, close, _, change = match(base, trial, e, sign)
        row = dict(seed=seed, e=e, sign=sign, writes=len(h), change=change)
        if phase == "point":
            row["local"] = {
                str(r): reading(close, r)
                for r in (acquire.SOURCES if e == 61 else [61])
                if r != e
            }
        else:
            row["local"] = reading(loop, 12)
            if phase == "fine":
                row["contact"] = reading(close, 60)
            elif seed == later.SEED:
                row["other"] = reading(loop, 39)
        rows.append(row)
        for level, tol in enumerate(LEVELS):

            def add(label, obs, pred, mask):
                totals[level].setdefault(label, Counter()).update(
                    count(obs, pred, mask, len(close))
                )

            v = hits(loop, tol)
            y = hits(close, tol)
            vertex = np.ones_like(v, bool)
            remote = np.arange(len(y)) != e
            for label in ("vertex", "ring", "surface", "faster"):
                add(label, v, m[label][e], vertex)
            add("shifted", v, m["vertex"][(e + 1) % len(y)], vertex)
            add("local12", v, m["vertex"][e], np.arange(len(v)) == 12)
            for label in ("seam", "graph", "point"):
                if label in m:
                    add(label, y, m[label][e], remote)
    data = dict(
        receipt=packet.digest(acquire.paths(phase)[0]),
        writes=writes,
        incidence_difference=structural(m),
        summary=totals,
        rows=rows,
    )
    if phase == "point":
        data["degrees"] = {
            str(e): float(np.rad2deg(theta[e, 61])) for e in acquire.SOURCES
        }
    return data


def late(phase, refs):
    rows = []
    m = chart.maps(refs[later.SEED][0])
    for key, _, trial in later.load(phase):
        seed, w, e, sign = key if phase == "repeat" else (later.SEED, *key)
        base = refs[seed]
        loop, _, diff, change = match(base, trial, e, sign, w)
        pair = m["edges"][e]
        first = np.flatnonzero(loop[w] > 0)
        before = np.argwhere(diff[:w])
        prepared = bool(
            np.array_equal(first, pair)
            and not loop[:w].any()
            and (np.array_equal(before, [[w - 1, e]]) if w else not diff[0].any())
        )
        row = dict(
            seed=seed,
            w=w,
            e=e,
            sign=sign,
            writes=len(trial[2]),
            change=change,
            first_loops=first.tolist(),
            source=pair.tolist(),
            gains=before.tolist(),
            prepared=prepared,
            deltas=loop[w, pair].tolist(),
        )
        for v in (12, 39):
            direct = np.flatnonzero(diff[w] & (m["angle"][:, v] == 0))
            row[str(v)] = dict(
                direct=direct.tolist(),
                angle=float(m["angle"][e, v]),
                isolated=bool(prepared and not len(direct)),
                **reading(loop, v),
            )
        rows.append(row)
    return dict(receipt=packet.digest(acquire.paths(phase)[0]), rows=rows)


def report():
    refs = {}
    data = dict(thresholds=LEVELS)
    for k in acquire.CAMPAIGNS:
        data[k] = scan(k, refs)
    data["controls"] = {str(s): len(h) for s, (_, _, h) in refs.items()}
    for phase in ("later", "repeat"):
        data[phase] = late(phase, refs)
    return data


if __name__ == "__main__":
    data = report()
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    for k in acquire.CAMPAIGNS:
        print(k, data[k]["summary"][0]["local12"])
