"""Locate cancellations from held-out histories and read their independent meters."""

import json
import numpy as np
from .. import response, records
from ..relay import loops, prepare
from .run import HERE, SEEDS

ROOT = HERE / "sample"


def choose(info, tape):
    start, end, current, mesh = response.observed(info, tape)
    rings = [[a for a, _ in prepare.face(info, k)] for k in range(mesh.corners)]
    for t in range(1, len(current)):
        for k, r in enumerate(rings):
            x = start[t, r]
            if (x == 0).sum() != 1 or (x == 2).sum() != 1 or (end[t, r] != 1).any():
                continue
            border = np.isin(mesh.pair, r).sum(axis=1) == 1
            if current[t, border].any():
                continue
            paths = []
            for step in (1, -1):
                i = int(np.argmax(x))
                route = [r[i]]
                while x[i] != 0:
                    i = (i + step) % len(r)
                    route.append(r[i])
                paths.append(dict(path=route))
            return dict(write=t + 1, corner=k, ring=r, paths=paths)
    return None


def truth(info, tape, r):
    _, _, f, m = response.observed(info, tape)
    ring = np.isin(m.pair, r["ring"]).all(axis=1)
    key = {tuple(e): j for j, e in enumerate(m.pair.tolist())}
    matches = []
    for label, p in zip(("a", "b"), r["paths"]):
        expected = np.zeros(len(m.pair))
        for a, b in zip(p["path"], p["path"][1:]):
            expected[key[min(a, b), max(a, b)]] = 1 if a > b else -1
        if np.array_equal(expected[ring], f[r["write"] - 1, ring]):
            matches.append(label)
    if len(matches) != 1:
        raise ValueError("unexpected current on the ring")
    return matches[0]


def read(name, info, tape):
    r = choose(info, tape)
    row = dict(writes=info["passes"], launch=r)
    if not r:
        return row
    h = min(20, info["passes"] - r["write"])
    if h:
        # 'before' restricts to the first following sample by label alone.
        _, test = loops.analyze((name, r, r["write"] + 1, info, tape), horizon=h)
        for scores in test.values():
            scores["next"] = scores.pop("before")
        row.update(horizon=h, **test)
    row["truth"] = truth(info, tape, r)
    return row


def run():
    rows = {name: read(name, i, t) for name, i, t in records.cases(ROOT)}
    assert set(rows) == {f"shuttle/L2-{s}/quiet" for s in SEEDS}
    return dict(manifest=records.booking.digest(ROOT / "manifest.json"), cases=rows)


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, allow_nan=False, indent=1) + "\n"
    )
    for k, r in result["cases"].items():
        if "actual" not in r:
            print(k, r)
            continue
        s = r["actual"]
        print(
            k,
            r["writes"],
            r["launch"]["write"],
            r["launch"]["corner"],
            r["horizon"],
            r["truth"],
            *(round(s[z]["score"], 3) for z in ["all", "ring", "outside", "next"]),
            round(s["all"]["gap"] / 2, 3),
            round(s["all"]["tail_" + r["truth"]], 5),
        )
