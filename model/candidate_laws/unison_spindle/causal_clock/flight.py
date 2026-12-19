"""Could the cone of the two-band fit carry the observed out-and-back transfers?"""

import json

import numpy as np

from ...unison_loom import relativity as kg
from . import records as rec


def unit(x):
    return x / np.linalg.norm(x)


def separation(a, b):
    """Projection gap valid on the whole spherical convex hull on each side."""
    axis = unit(unit(a.sum(axis=0)) - unit(b.sum(axis=0)))
    x, y = (a @ axis).min(), (b @ axis).max()
    return float(x - y) if x > 0 > y else 0.0


def read(info, trips):
    faces = np.asarray(info["faces"])
    xyz = kg.chart(faces).xyz
    inst = kg.instrument(info)
    speed = kg.H * np.sqrt(inst["model"]["speed2"])
    rows = []
    for k, trip in enumerate(trips):
        route = trip["moves"]
        n = trip["depth"]
        start, turn = route[0][2], route[n - 1][3]
        labels = route[-1][0] - route[0][0]
        a, b = xyz[faces[start]], xyz[faces[turn]]
        x, y = [
            np.intersect1d(faces[i], faces[j])
            for _, _, i, j, _ in (route[0], route[n - 1])
        ]
        if len(x) != 2 or len(y) != 2:
            raise ValueError("no common side")
        point = np.linalg.norm(unit(a.sum(axis=0)) - unit(b.sum(axis=0)))
        edge = 0.0 if n == 1 else separation(xyz[x], xyz[y])
        home = separation(a, b)
        rows.append(
            dict(
                index=k,
                start=start,
                turn=turn,
                depth=n,
                budget=labels + 1,
                point=point,
                edge=edge,
                home=home,
            )
        )
    out = {}
    for label in ("point", "edge", "home"):
        ratios = np.array([2 * r[label] / (speed * r["budget"]) for r in rows])
        out[label] = dict(
            excluded=[k for k, x in enumerate(ratios) if x > 1 + 1.0e-8],
            double=int((ratios > 2 + 1.0e-8).sum()),
            maximum=ratios.max(),
            witness=rows[int(ratios.argmax())],
        )
    return dict(speed=speed, tests=out)


def report():
    histories = json.loads((rec.HERE / "records.json").read_bytes())["cases"]
    out = {}
    for key, info, tape, signs, diff in rec.receipts():
        observed = rec.record(info, tape)
        if json.loads(json.dumps(observed["trips"])) != histories[key]["trips"]:
            raise ValueError("incorrect events")
        o = out[key] = read(info, observed["trips"])
        print(
            key,
            o["speed"],
            [
                (k, len(v["excluded"]), round(v["maximum"], 3))
                for k, v in o["tests"].items()
            ],
            flush=True,
        )
    return dict(manifests=rec.PINS, results=out)


if __name__ == "__main__":
    (rec.HERE / "flight.json").write_text(
        json.dumps(report(), allow_nan=False, indent=1) + "\n"
    )
