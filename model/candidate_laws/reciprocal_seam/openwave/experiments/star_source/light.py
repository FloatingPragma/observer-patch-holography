"""Measure a marked light response on the same six source preparations."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import shortest_path

from ....electric import repair_terms, swap_term
from ...row_29.forced_step.forced_step import sphere_chart
from ...receipts import matches
from .chart import TREE, enroll_graph, manifest, potentials, require
from .compare import choose, inputs, SIGNS

HERE = Path(__file__).resolve().parent
H = 1 / 3


def survey():
    meta = manifest()
    graph, reverse, enrolled, hubs, sites, points = choose()
    _, probes = inputs(graph, enrolled, hubs, sites, points)
    chart = sphere_chart("Level 4", "archived enrollment", graph, reverse, enrolled)
    # Exercise every face touching the first source.
    faces = sorted(
        f
        for f in range(chart.faces)
        if any(hubs[0] in chart.seams[e] for e in chart.curl[f])
    )
    taps = {
        home: [chart.index[tuple(sorted((tree[i], tree[j])))] for i, j in TREE]
        for home, tree, _ in probes
    }
    require(
        all(
            set(row).isdisjoint(
                set(chart.index[e] for e in chart.seams if set(e).intersection(sites))
            )
            for row in taps.values()
        ),
        "Overlapping stock",
    )
    entries = [
        (i, f, s) for f, blocks in enumerate(chart.curl) for i, s in blocks.items()
    ]
    i, f, s = zip(*entries, strict=True)
    c = coo_matrix(
        (s, (i, f)), shape=(len(chart.seams), chart.faces), dtype=int
    ).tocsr()
    ends = np.array(chart.seams)
    divergence = coo_matrix(
        (
            np.tile([1, -1], len(ends)),
            (ends.ravel(), np.repeat(np.arange(len(ends)), 2)),
        ),
        shape=(len(graph), len(ends)),
        dtype=int,
    ).tocsr()
    require((divergence @ c).nnz == 0, "The circulation changed a source charge")
    adj = enroll_graph(graph, enrolled)
    baseline = []
    for signs in SIGNS:
        demands = [
            (v, q)
            for h, pol in zip(hubs, signs, strict=True)
            for v, q in ([(h, -3)] if pol == -1 else [(int(k), 1) for k in graph[h]])
        ]
        v = potentials(adj, hubs, demands)
        baseline.append(divergence.T @ v)
    baseline = np.array(baseline).T
    require(np.max(abs(c.T @ baseline)) < 1e-10, "Nonstationary background")
    # Distinguish a real pulse from a changed clock. The two sign commands
    # plus zero are tested in each of the six stationary fields.
    launch = c[:, faces].toarray().astype(float)
    areas = np.asarray(chart.areas, float)
    levels = np.array([0, 1, -1])
    start = (
        baseline[:, None, :, None]
        + launch[:, :, None, None] * levels[None, None, None, :]
    )
    width = start.shape[1:]

    def advance(e, b):
        b = b - H * (c.T @ e) / areas[:, None]
        return e + H * (c @ b), b

    e = start.reshape(len(ends), -1)
    b = np.zeros((len(areas), e.shape[1]))
    first = {}
    gains = {}
    threshold = 1e-6
    n = 32
    span = int(shortest_path(adj, indices=hubs[0], unweighted=True)[hubs[2]])
    require(span >= 2 * n, "A participating ledger might seal too soon")
    resolved = Counter()
    error = 0.0
    for t in range(n + 1):
        bank = e.reshape(-1, *width)
        signal = bank[:, :, :, 1] - bank[:, :, :, 0]
        reverse = bank[:, :, :, 2] - bank[:, :, :, 0]
        error = max(
            error,
            float(np.max(abs(signal - signal[:, :, :1]))),
            float(np.max(abs(signal + reverse))),
        )
        for home, indices in taps.items():
            peak = float(np.max(abs(signal[indices, :, 0])))
            if peak >= threshold:
                first.setdefault(home, t)
                gains[home] = max(gains.get(home, 0), peak)
                resolved[home] += 1
        e, b = advance(e, b)
    require(error < 1e-10, "Measured a dependence on the source signs")
    require(
        len(first) == len(taps),
        "A receiver cannot distinguish the two pulse orientations",
    )
    # On fresh copies each guide edge can be an identical neutral clock.
    # For both stock orders the swap reads zero increment and the primary
    # leaves the clock unchanged. All common electric contributions are scalar.
    words = [(0, 4), (4, 0)]
    exchange = np.zeros((2, 2))
    for v in [0, 4]:
        (t,) = repair_terms(v, 4 - v)
        require((t.left, t.right, t.flux) == (v, 4 - v, 0), "Unexpected primary")
        swap = swap_term(v, 4 - v)
        require(
            (swap.left, swap.right, swap.flux) == (4 - v, v, 0), "Invalid clock reading"
        )
        exchange[words.index((swap.left, swap.right)), words.index((v, 4 - v))] = 1
    # The load and electric diagonals are common to both words.
    eigen, basis = np.linalg.eigh((np.eye(2) - exchange) / 2)
    clock = [
        round(
            float(
                abs(
                    (basis @ np.diag(np.exp(-1j * j * np.pi * eigen / 2)) @ basis.T)[
                        1, 0
                    ]
                )
                ** 2
            ),
            12,
        )
        for j in range(5)
    ]
    return dict(
        meta=meta,
        horizon_witness_hops=span,
        launch_faces=faces,
        field_steps=n,
        threshold=threshold,
        source_words=len(SIGNS),
        receivers=len(taps),
        taps_per_receiver=len(TREE),
        first_resolved_by_step=dict(sorted(Counter(first.values()).items())),
        pulse_readings_over_threshold=sum(resolved.values()),
        weakest_peak=round(min(gains.values()), 10),
        site_167=dict(
            seams=[chart.seams[i] for i in taps[167]],
            first_resolved=first[167],
            peak=round(gains[167], 10),
        ),
        maximum_numerical_mismatch_below=1e-10,
        neutral_hand_in_quarter_turns=clock,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = survey()
    if args.verify:
        require(
            matches(HERE / "light.json", record), "Changed field or clock comparison"
        )
        print(
            "Verified six source words, field transfers and neutral clock operations."
        )
    else:
        print(json.dumps(record, indent=2))
