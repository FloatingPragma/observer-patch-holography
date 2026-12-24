"""Predict distances between other homes from one station's reciprocal delays."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys

import numpy as np

from . import routes, read

HERE = routes.HERE
TOL = 1.0


def read_case(args):
    root, key, trip = args
    info, _, _, pins = routes.larger.read(root, "spindle", key)
    local = root / "spindle" / key
    log = json.loads((local / "home.json").read_bytes())
    with np.load(local / "pass.npz") as t, np.load(local / "versions.npz") as b:
        tape, book = dict(t), dict(b)
    homes = [m[2] for m in trip["moves"]]
    packets = list(read.observer.packets(log, tape, book))
    seals, delays, via = [], [], []
    for h in homes:
        a, _, _, receipt = read.observer.delivered(
            log, tape, book, h, corner_bundle=True
        )
        if a != info or receipt["active_sha256"] != pins[0]["active_sha256"]:
            raise ValueError("different delivered history")
        seals.append(receipt)
        _, items = read.observer.delivery.receive(log, packets, h)
        indexed = {p: (lag, peer) for p, lag, peer in items}
        delays.append([indexed[j][0] for j in homes])
        via.append([indexed[j][1] for j in homes])
    np.testing.assert_array_equal(delays, np.array(delays).T)
    print(key, len(homes), flush=True)
    return key, dict(
        homes=homes,
        stops=trip["stops"],
        budget=trip["budget"],
        labels=info["passes"],
        seals=seals,
        delays=delays,
        via=via,
    )


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def error(points, d, omit=None):
    i, j = np.triu_indices(len(points), 1)
    if omit is not None:
        use = (i != omit) & (j != omit)
        i, j = i[use], j[use]
    delta = np.linalg.norm(points[i] - points[j], axis=1) - d[i, j]
    k = np.abs(delta).argmax()
    return dict(
        count=len(delta),
        miss=int((np.abs(delta) > TOL).sum()),
        mean=float(np.abs(delta).mean()),
        maximum=float(abs(delta[k])),
        worst=[int(i[k]), int(j[k])],
        prediction=float(delta[k] + d[i[k], j[k]]),
    )


def scores(data):
    faces = routes.rec.sphere.sphere(3)
    xyz = routes.sky.round_chart(faces).xyz
    centres = unit(xyz[faces].sum(1))
    first = data["L3-1804"]
    i, j = first["stops"][:2]
    u, v = [centres[first["homes"][k]] for k in (i, j)]
    scale = first["delays"][i][j] / np.linalg.norm(u - v)
    out = {}
    for key, row in data.items():
        n = centres[row["homes"]]
        d = np.asarray(row["delays"])
        by_owner = {}
        for i, home in enumerate(row["homes"]):
            keep = np.arange(len(d)) != i
            delta = n[keep] - n[i]
            bearings = dict(
                raw=n[keep],
                relative=unit(delta),
                plane=unit(delta - (delta @ n[i])[:, None] * n[i]),
            )
            by_owner[home] = {}
            for name, sky in bearings.items():
                points = np.zeros_like(n)
                points[keep] = sky * d[i, keep, None]
                report = error(points, d, i)
                if i in row["stops"]:
                    a, b = [j for j in row["stops"] if i != j]
                    report["third"] = float(np.linalg.norm(points[a] - points[b]))
                by_owner[home][name] = report
        out[key] = dict(
            receivers=by_owner,
            shared=error(n * scale, d),
            projected=error((n - (n @ n[0])[:, None] * n[0]) * scale, d),
        )
    return dict(scale=scale, cases=out)


if __name__ == "__main__":
    jobs = json.loads((HERE / "routes.json").read_bytes())
    with ProcessPoolExecutor(max_workers=3) as pool:
        data = dict(
            pool.map(
                read_case,
                [(Path(sys.argv[1]), key, r["best"][0]) for key, r in jobs.items()],
            )
        )
    (HERE / "inboxes.json").write_text(json.dumps(data, indent=1) + "\n")
    (HERE / "directions.json").write_text(
        json.dumps(scores(data), indent=1, allow_nan=False) + "\n"
    )
