"""Can two openings and six actual colour labels give the camera's charged groups?"""

import argparse
import json
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..cut_weak.study import cameras, COLOUR, camera
from .law import Record, Q, build
from ...runner import check

OUT = Path(__file__).with_name("camera.json")
READ = (0, 1, 2, 3, 4, 6, 8)


def preparations(mounted=False):
    data = json.loads((camera.HERE / "record.json").read_text())
    owners = camera.camera.load_camera()
    for layout, cuts in zip(data["layouts"], cameras(mounted), strict=True):
        sites = layout["sites"] + [layout["probe"]]
        labels = [6, 1, 1, 0, 1, 1, 6, 1, 1, 0]
        for j in COLOUR:
            labels[j] = owners[sites[j]].colour
        assert sorted(labels) == [0, 0, 1, 1, 1, 3, 3, 3, 6, 6]
        edges = tuple(cuts)
        fields = []
        for a, b in edges:
            g = nx.Graph(edges)
            g.remove_edge(a, b)
            fields.append(sum(Q[labels[i]] for i in nx.node_connected_component(g, a)))
        start = Record(tuple(labels), tuple(fields), (0,) * len(edges))
        assert start.exterior(edges) == (0,) * len(sites)
        yield data["manifest_sha256"], sites, edges, start


def classify(words):
    tags = np.array([w.tags for w in words], dtype=int)
    assert not (tags == 2).any()
    weak = (tags == 4) | (tags == 5)
    colour = (tags == 1) | (tags == 3)
    triples = weak[:, :9].reshape(-1, 3, 3).sum(axis=-1)
    full = weak.sum(axis=-1) == 4
    grouped = full & (triples == 1).all(axis=-1) & weak[:, 9]
    parent = full & colour[:, COLOUR].all(axis=-1)
    pulse = np.array([Q[i] for i in range(7)])[tags] / 3.0
    assert abs(pulse.sum(axis=-1)).max() < 1e-12
    return dict(
        both_open=full,
        original_seats=parent,
        three_groups=grouped,
        other_grouping=grouped & ~parent,
        N=grouped & (tags[:, 9] == 4),
        P=grouped & (tags[:, 9] == 5),
        N_core=grouped * (tags[:, 9] == 4) * pulse[:, 4],
        P_core=grouped * (tags[:, 9] == 5) * pulse[:, 4],
        all_core=pulse[:, 4],
    )


def trial(sites, edges, start):
    words, k, d, h = build(start, edges)
    masks = classify(words)
    v = np.zeros(len(words))
    v[0] = 1.0
    work = float(h[0, 0])
    rows = []
    for t, a in enumerate(
        expm_multiply(-1j * h, v, start=0, stop=max(READ), num=1 + max(READ))
    ):
        if t not in READ:
            continue
        p = abs(a) ** 2
        assert abs(p.sum() - 1) < 1e-10
        electric = float(p @ d)
        exchange = float(np.vdot(a, k @ a).real)
        assert abs(electric + exchange - work) < 1e-9
        read = {key: float(m @ p) for key, m in masks.items()}
        read.update(electric=electric, exchange=exchange)
        rows.append(dict(count=t, **{key: round(x, 10) for key, x in read.items()}))
    return dict(
        sites=sites,
        edges=[list(e) for e in edges],
        tags=list(start.tags),
        field=list(start.field),
        columns=len(words),
        initial=work,
        stops=rows,
    )


def run(mounted=False):
    data = []
    for manifest, sites, e, w in preparations(mounted):
        data.append(trial(sites, e, w))
    return dict(manifest_sha256=manifest, layouts=data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    result = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(OUT.read_text()))
    for case in result["layouts"]:
        print(case["columns"], case["stops"][2], case["stops"][-1])
