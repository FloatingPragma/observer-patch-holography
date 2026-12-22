"""Ordinary follow-up at the other relays, including the alternate at 309."""

from pathlib import Path
import json
import sys
import numpy as np
from . import mirror, outcomes, ordinary as o, read, settle as s, travel

KEY = "L2-1632007"


def choices(root):
    source = outcomes.manifest(root, "ordinary.json")["cases"]
    scores = json.loads((s.HERE / "selection.json").read_bytes())
    selected = {k: v["selected"] for k, v in scores["cases"].items()}
    info, tape, _, _ = read.delivered(o.load(root, KEY, source[KEY]), 309)
    moves, visits = o.first(20, 309, 0, o.contacts(info, tape))
    (at,) = [i for i, h in enumerate(moves) if h[1] == 318]
    if moves[-1][0] != 23:
        raise ValueError("wrong trip")
    selected[KEY] = dict(
        anchor=309,
        far=318,
        moves=moves,
        contacts=visits,
        span=3,
        start=20,
        at=at,
        value=0,
    )
    return selected


def arms(selected):
    return {
        tag: setting
        for k, v in selected.items()
        if k != mirror.chosen()[0]
        for tag, setting in mirror.arms((k, v)).items()
    }


def pin():
    return dict(
        **mirror.pin(),
        plan=s.digest(s.HERE / "REMOTE_PLAN.md"),
        ordinary=s.digest(s.HERE / "ordinary.json"),
    )


if __name__ == "__main__" and sys.argv[1] == "run":
    lab, root, dest = map(Path, sys.argv[2:])
    s.repeat.generate(lab, dest, arms(choices(root)), pin(), task=mirror.one)


def examine(data, other, trip):
    """What is unchanged locally before the proposed return?"""
    a, b = trip["anchor"], trip["far"]
    start = trip["start"]
    end = start + trip["span"]
    orig = o.contacts(*data[:2])
    alt = o.contacts(*other[:2])
    row = trip["contacts"][-1]
    if row[3] != a or row[0] != end:
        raise ValueError("wrong endpoint")
    incidents = s.memory.chart(data[0])[2][a]
    upto = min(end, len(alt[0]))
    unchanged = {
        field: np.array_equal(
            data[1][field][start:upto, incidents],
            other[1][field][start:upto, incidents],
        )
        for field in ("lo", "hi")
    }
    earlier = (end - start - 1) * 3 + row[4]
    for i, tag in enumerate(("words", "partners")):
        unchanged[tag] = np.array_equal(
            orig[i][start:end, a].ravel()[:earlier],
            alt[i][start:end, a].ravel()[:earlier],
        )

    def signed(idx):
        t, i, j = trip["moves"][idx]
        if t > len(alt[0]):
            return None
        if idx == trip["at"] - 1 and j != b:
            raise ValueError("wrong relay")
        (k,) = np.flatnonzero(alt[1][t - 1, i] == j)
        code = int(alt[0][t - 1, i, k])
        return code == (12 if trip["value"] == 0 else 68)

    return dict(
        earlier_A_unchanged=unchanged,
        receives_B=signed(trip["at"] - 1),
        forwards_B=signed(trip["at"]),
        receives_A=signed(-1),
    )


def extra(root, trip):
    source = outcomes.manifest(root, "ordinary.json")["cases"]
    info, tape, _, _ = read.delivered(o.load(root, KEY, source[KEY]), 309)
    points = [309] + [m[2] for m in trip["moves"]]
    f = np.asarray(info["faces"])[points]
    x = travel.geometry.chart(info["faces"]).xyz[f]
    c = travel.chords(x)
    chain, via = travel.path(c)
    a, b = x[0], x[trip["at"]]
    supports = {}

    def axis(tag, d):
        norm = np.linalg.norm(d)
        if norm < 1e-10:
            return
        u = d / norm
        low = min(a @ u)
        high = max(b @ u)
        if low > 0 > high:
            supports[tag] = dict(
                axis=u.tolist(),
                low=float(low),
                high=float(high),
                gap=float(low - high) - 1e-9,
            )

    for i, v in enumerate(a):
        for k, w in enumerate(b):
            axis(f"vertex-{i}-{k}", v - w)
            side = a[(i + 1) % 3] - v
            foot = v + side * ((w - v) @ side) / (side @ side)
            axis(f"projection-{i}-{k}", foot - w)
    best = {
        kind: max(
            (tag for tag in supports if tag.startswith(kind)),
            key=lambda k: supports[k]["gap"],
        )
        for kind in ("vertex", "projection")
    }
    r = json.loads((s.HERE / "outcomes.json").read_bytes())["ordinary"][KEY]
    w = r["ruler"]["radius_floor"] - 1e-8
    second = json.loads((s.HERE / "full.json").read_bytes())[KEY]
    floors = dict(original=w, **{k: v["W"] for k, v in second.items()})
    return dict(
        route=trip,
        faces=[f[0].tolist(), f[trip["at"]].tolist()],
        chain=chain,
        via=[points[i] for i in via],
        supports={k: supports[t] for k, t in best.items()},
        bounds={
            k: dict(
                chain=x * chain,
                **{i: 2 * x * supports[t]["gap"] for i, t in best.items()},
            )
            for k, x in floors.items()
        },
    )


def report(root, old, new):
    source = outcomes.manifest(root, "ordinary.json")["cases"]
    first = outcomes.manifest(old, "mirror.json")
    rest = outcomes.manifest(new, "remote.json")
    selected = choices(root)
    if any(rest[k] != v for k, v in pin().items()) or list(rest["cases"]) != list(
        arms(selected)
    ):
        raise ValueError("panel changed")
    results = {}
    for k, v in selected.items():
        batch, location = (first, old) if k == mirror.chosen()[0] else (rest, new)
        group = {tag: batch["cases"][tag] for tag in mirror.arms((k, v))}
        results[k] = outcomes.compare(root, location, k, v, source[k], group, examine)
    return dict(alternate=extra(root, selected[KEY]), results=results)


if __name__ == "__main__" and sys.argv[1] == "read":
    print(json.dumps(report(*map(Path, sys.argv[2:])), indent=1, allow_nan=False))
