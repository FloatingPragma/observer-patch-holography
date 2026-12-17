"""Closed booked laps and one scalar electric receiver per panel.

Only this sampler and the final independent checks see the enrolments,
face chart, orientation key and launches together. The receiver tables
have scrambled lap numbers and independently reversed starts.
"""

import argparse
import gzip
import json
from itertools import pairwise

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from . import registration, tap_address

BASE = 10**17
SCALE = 10**11
STRIDE = {1: 8, 2: 11}
HERE = registration.HERE
FILE = HERE / "lap_tapes.json.gz"


def ordered_lap(links, source):
    # Moving a positive from small to large subtracts one. Use the
    # orientation of the measured unit electric change.
    oriented = nx.DiGraph()
    for k in np.flatnonzero(source):
        a, b = links[k]
        oriented.add_edge(b, a) if source[k] > 0 else oriented.add_edge(a, b)
    lap = [a for a, _ in nx.eulerian_circuit(oriented, source=min(oriented))]
    assert len(lap) == np.count_nonzero(source)
    return lap


def sharp_loop(graph, links, lap):
    """Pay the divergence at every owner, execute one circuit, keep the stocks."""
    origin = lap[0]
    a, b, lower = sorted(set(graph).difference(lap))[:3]
    labels = dict.fromkeys(graph, 0)
    labels[origin] = labels[a] = labels[b] = 1
    labels[lower] = 5
    initial = labels.copy()
    e = dict.fromkeys(links, 0)
    for i in (origin, a, b):
        for u, v in pairwise(nx.shortest_path(graph, i, lower)):
            e[min(u, v), max(u, v)] += 1 if u < v else -1
    for i in labels:
        assert (
            sum((1 if i < j else -1) * e[min(i, j), max(i, j)] for j in graph[i])
            == CHARGE_THIRDS[labels[i]]
        )
    ref = e.copy()
    for u, v in pairwise(lap + lap[:1]):
        i, j = sorted((u, v))
        assert labels[u] == 1 and labels[v] == 0
        z = swap_term(labels[i], labels[j], e[i, j])
        assert z.amplitude == 1
        labels[i], labels[j], e[i, j] = z.left, z.right, z.flux
    assert initial == labels
    return np.array([e[k] - ref[k] for k in links], dtype=np.int64)


def trials(links, c):
    graph = nx.Graph(links)
    laps = []
    for col in c.T:
        lap = ordered_lap(links, col)
        reverse = [lap[0], *reversed(lap[1:])]
        np.testing.assert_array_equal(sharp_loop(graph, links, lap), col)
        np.testing.assert_array_equal(sharp_loop(graph, links, reverse), -col)
        laps.append(lap)
    return laps


def program(level, panel, n):
    rng = np.random.default_rng(730000 + level * 19 + panel)
    return rng.permutation(n), rng.choice([-1, 1], size=n)


def traces(c, corners, rows, last):
    """Dual propagation. One row for each of the specified receiving links.

    The integer scale is fixed. Round the area multiplication before
    applying the Laplacian so that the forcing has no constant mode.
    """
    assert BASE % SCALE == 0
    k = np.asarray(corners, dtype=np.int64)
    lap = c.T @ c
    degree = np.diag(lap)
    assert np.all(degree <= k) and k.max() <= 80 and k.min() >= 5
    np.testing.assert_array_equal(abs(lap).sum(axis=0), 2 * degree)
    y = c[rows].astype(np.int64) * BASE
    prev = y.copy()
    divisor = BASE // SCALE
    result = []
    max_scaled = 0
    for n in range(last + 1):
        peak = int(abs(y).max())
        max_scaled = max(peak, max_scaled)
        assert 4 * peak + 3 * int(k.max()) < 2**63
        result.append((y + divisor // 2) // divisor)
        if n == last:
            break
        q = (4 * y + 3 * k) // (6 * k)
        assert 3 * max_scaled + int(abs(q).max()) * 2 * int(degree.max()) < 2**63
        y, prev = 2 * y - prev - q @ lap, y
    # The roundoff bound is last*sqrt(2n)/(2*BASE*min(g)) plus
    # 1/(2*SCALE). Use upper rational bounds on sqrt(2n).
    assert len(k) <= 94 and last <= 2200
    assert last * 14 * 120 * SCALE < 9 * BASE
    return np.array(result)


def make(mounted=False):
    surveys = []
    for level in [1, 2]:
        row, links, _, c, _ = tap_address.component(level, mounted)
        tours = trials(links, c)
        assert len(tours) == c.shape[1]
        keys = tap_address.TAPS[level]
        sensors = [links.index(k) for k in keys]
        n = len(tours)
        centres = 1 + STRIDE[level] * np.arange(2 * n)
        slots = centres[:, None] + np.arange(-1, 2)
        y = traces(c, row["corners"], sensors, int(centres[-1]) + 1)
        panels = []
        for i, pair in enumerate(keys):
            perm, sign = program(level, i, n)
            record = y[slots, i][:, :, perm] * sign
            panels.append({"link": list(pair), "triples": record.tolist()})
        surveys.append(
            {
                "level": level,
                "manifest_sha256": row["manifest_sha256"],
                "archive_sha256": row["archive_sha256"],
                "corners_cap": 3 * 20 * 4**level,
                "centres": centres.tolist(),
                "panels": panels,
            }
        )
    return {
        "release": registration.RELEASE,
        "seed": registration.SEED,
        "scope": "Simulated electric differences from the parked preparation. Triples of local writes about each centre, one lap per column. Each panel uses a private order and independent orientation choices.",
        "scale": SCALE,
        "surveys": surveys,
    }


def pack(data):
    return gzip.compress(
        json.dumps(data, separators=(",", ":")).encode(), compresslevel=9, mtime=0
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--save", action="store_true")
    args = parser.parse_args()
    deposit = pack(make(args.mounted))
    if args.save:
        FILE.write_bytes(deposit)
    else:
        assert gzip.decompress(deposit) == gzip.decompress(FILE.read_bytes())
    print(FILE.name, registration.digest(FILE))
