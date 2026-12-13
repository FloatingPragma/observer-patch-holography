"""Lift the neutral flight records to identically polarized mobile colours."""

from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ... import source
from ...research.free_records.box import cli
from ..rest_reference import step

EXTRA = {4162: 5, 4169: 1, 172: 5, 173: 1}
WRITES = [[4174, 4162, 3], [4169, 4174, 1], [175, 172, 3], [173, 175, 1]]


def neutralize(chart):
    with np.load(source.RUNS / "level4-seed2026120113.npz") as run:
        ports, _ = source.native_inputs(
            run["neighbors"], run["reverse"], run["primary_rows"]
        )
    graph = nx.Graph((i, int(j)) for i, p in enumerate(ports) for _, j in p)
    sites = chart["holders"]
    graph.remove_edges_from(pairwise(sites))
    held = dict(chart["held"])
    assert not set(EXTRA).intersection(set(held) | set(sites))
    held.update(EXTRA)
    need = np.zeros(len(ports), int)
    need[sites] = 1
    for i, label in held.items():
        need[i] = {1: 1, 5: -3}[label]
    assert need.sum() == 0
    for i, j, flux in chart["fixed"] + WRITES:
        assert graph.has_edge(i, j)
        need[i] -= flux
        need[j] += flux
    assert not need.any()
    counts = sorted(
        len(group.intersection(sites)) for group in nx.connected_components(graph)
    )
    minimum = sum(4 * ((n + 2) // 3) - n for n in counts)
    assert minimum == len(held) == 72
    return dict(
        extra_labels=sorted(map(list, EXTRA.items())),
        extra_writes=WRITES,
        path_colours=len(sites),
        component_loads=counts,
        held_lowers=sum(t == 5 for t in held.values()),
        held_colours=sum(t == 1 for t in held.values()),
    )


def detector(k):
    # Signs are read by the k marked receivers, using only local colour rotations.
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    x = np.ones((1, 1))
    for _ in range(k):
        x = np.kron(x, h)
    parity = np.array([i.bit_count() % 2 for i in range(2**k)])
    same = parity[:, None] == parity[None, :]

    def outcomes(v, mask):
        rho = np.outer(v, v)
        return np.diag(x @ (rho * mask) @ x.T).round(14).tolist()

    rows = []
    for bit in (0, 1):
        product = x[:, bit * (2**k - 1)]
        joint = np.zeros(2**k)
        joint[[0, -1]] = [1 / np.sqrt(2), (-1) ** bit / np.sqrt(2)]
        rows.append(
            dict(
                private_bit=bit,
                product=outcomes(product, 1),
                copied_parity=outcomes(product, same),
                encoded=outcomes(joint, 1),
                copied_colour=outcomes(joint, np.eye(2**k)),
            )
        )
    return dict(markers=k, x_words=rows)


def read(mounted=False):
    chart = step.wire(mounted)
    src = json.loads(Path(step.__file__).with_name("passage.json").read_bytes())
    for key in ("seed", "release", "manifest_sha256"):
        assert src[key] == chart[key]
    assert len(chart["layers"]) == src["sweep_counts"] == 5
    rows = []
    for case in src["trials"]:
        if (case["d"], case["sweeps"]) != (0.7, 76):
            continue
        rate = case["close"][-1]
        rows.append(
            dict(
                target=case["target_size"],
                split=case["split"],
                positions=case["ports"],
                compact_and_far=rate,
                copied_and_correct_and_compact_and_far=rate / 2,
            )
        )
    assert [(q["target"], q["split"]) for q in rows] == [
        (1, False),
        (2, False),
        (2, True),
    ]
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        seed=chart["seed"],
        **neutralize(chart),
        counts=380,
        incident_offset=0.7,
        collisions=rows,
        colour=[detector(k) for k in (1, 2, 3)],
    )


if __name__ == "__main__":
    cli(read, __file__)
