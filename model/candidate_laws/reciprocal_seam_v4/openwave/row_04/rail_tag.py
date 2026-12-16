"""A tag, two terminal position readers and the repeated five-write release."""

from hashlib import sha256
import json
from math import hypot, log, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np

from ...dynamics import Sector

OUT = Path(__file__).with_suffix(".json")
PINS = {
    "eleven_faces": "69dbb566a871d5b36542fbd3c130fcd928369a36ea9e8859dcb08c6a6e97e32a",
    "rail_match": "bb008256086e03cc763cdfc9027f7f8abaf545387efc1143e59d9b01b35eb3e7",
}
TAGS = "52f2dd295d555278a258136c2dc85ed4c4bbae97fdae7491034b9f329d63e3bc"
NAMES = "GABCDEHJKLF"


def inputs():
    rows = []
    for name, pin in PINS.items():
        data = (OUT.parent.parent / "row_27" / f"{name}.json").read_bytes()
        assert sha256(data).hexdigest() == pin
        rows.append(json.loads(data))
    faces, rail = rows
    assert faces["rail_sha256"] == rail["rail_sha256"]
    return [faces["homes"][c] for c in NAMES], rail


def guide(tag):
    ids, rail = inputs()
    links = sorted(rail["edges"], key=lambda e: e[-1])
    edges = [(ids[i], ids[j]) for i, j, *_ in links]
    s = Sector(edges, {i: tag * int(i == ids[0]) for i in ids}, [0] * len(edges))
    order = [
        next(k for k, w in enumerate(s.words) if w[s.owners.index(i)] == tag)
        for i in ids
    ]
    return s, order


def codes(rail):
    return [
        {v[2]: j for j, v in enumerate(rail["panels"][n]["held"])} for n in ("P", "Q")
    ]


def extract(path):
    raw = Path(path).read_bytes()
    assert sha256(raw).hexdigest() == TAGS
    record = json.loads(raw)
    ids, rail = inputs()
    assert record["guide"] == ids and record["signals_sha256"] == rail["rail_sha256"]
    P, Q = codes(rail)
    rows = []
    for trial in record["trials"]:
        hits = passes = total = 0
        for _, _, a, b, good, bad in trial["rows"]:
            assert P[a] == Q[b]
            total += good + bad
            passes += good
            if P[a] == NAMES.index("J"):
                hits += good + bad
        assert total == record["shots"]
        launch = NAMES[ids.index(trial["launch"])]
        rows.append(
            [launch, trial["marked"], trial["tag"], trial["flip"], hits, passes]
        )
    return dict(shots=record["shots"], seed_counts=record["seed_counts"], rows=rows)


def report(sample):
    ids, rail = inputs()
    s, order = guide(1)
    U = np.column_stack([s.evolve(5, np.eye(11)[j])[order] for j in order])
    T = abs(U) ** 2
    j = NAMES.index("J")
    checks = {}
    for name in "GJ":
        i = NAMES.index(name)
        checks[name] = [
            round(float(a[j, i]), 12) for a in (abs(U @ U @ U) ** 2, T @ T @ T)
        ]
    g = pi / 4
    w = hypot(g, 1 / 216)
    p = (g * sin(w) / w) ** 2
    away = 1 - sqrt(1 - p)
    return dict(
        inputs=PINS,
        rail_tags_sha256=TAGS,
        panel_gaps=[min(np.diff(sorted(panel))).item() for panel in codes(rail)],
        schedule=[
            ["".join(NAMES[ids.index(i)] for i in s.edges[k]) for k in group]
            for group in s.layers
        ],
        hop=p,
        away_sum=away,
        odd_sum_floor=(sqrt(2 * away) - 5 / 36) ** 2 / 10,
        J_free_marked=checks,
        simultaneous_error=sqrt(log(2 * 24 / 0.0005) / (2 * sample["shots"])),
        sample=sample,
    )


if __name__ == "__main__":
    if len(sys.argv) == 2:
        fresh = report(extract(sys.argv[1]))
        if not OUT.exists():
            OUT.write_text(json.dumps(fresh, indent=1) + "\n")
        assert fresh["sample"] == json.loads(OUT.read_text())["sample"]
    print(json.dumps(report(json.loads(OUT.read_text())["sample"]), indent=1))
