"""Independent paths and full matrix cross-checks of the analytic recurrence."""

import json
from collections import deque

import numpy as np
import pytest
from flint import ctx

from ...chime import ports
from ...unison_loom import connection, reader
from . import analytic, commuting, packet, return_packet, read
from .run import HERE


def test_nonidentity():
    report = analytic.report()
    assert report == json.loads((HERE / "nonzero.json").read_bytes())
    for name in analytic.CASES:
        assert report[name]["certified"] == 1920
        assert report[name]["unresolved"] == []
        assert report[name]["observed_at_bound"] < 1920


def test_matrix():
    info, _ = packet.baseline.load()
    # Mesh uses the full ranks only to fix the initial appointments.
    with np.load(HERE / "feasible.npz") as f:
        info["ballots"] = f["ballots"].tolist()
    mesh = connection.Mesh(info)
    model = reader.layout(info)
    np.testing.assert_array_equal(mesh.ends, model.pair)
    cycles = analytic.rings(info)
    with np.load(analytic.LEDGER) as f:
        gains = f["gain"][:6]
    for z in [
        [],
        [(728, 1)],
        [(1882, 3)],
        json.loads((HERE / "b15_phases.json").read_bytes()),
    ]:
        phase = commuting.phase(z)
        links = reader.pulses(ports.H[model.port], phase)
        e = np.zeros_like(links)
        with ctx.workprec(180):
            values = (
                commuting.exact(gains, cycles, z)
                if z
                else analytic.centre(gains, cycles)
            )
            approx = commuting.approx(cycles, gains, phase)
            for row, expected, second in zip(gains, values, approx, strict=True):
                links, e = mesh.step(links, e, row)
                actual = connection.central(e)
                np.testing.assert_allclose(
                    actual, list(map(float, expected)), rtol=0, atol=1e-12
                )
                np.testing.assert_allclose(actual, second, rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="noncommuting"):
        commuting.phase(
            [(0, 1), (int(np.flatnonzero(model.port != model.port[0])[0]), 1)]
        )


def test_shortest_sources():
    # Independent of ring ordering or incidence matrices.
    info, _ = packet.baseline.load()
    pair = reader.layout(info).pair
    corners = [set(info["faces"][x]) & set(info["faces"][y]) for x, y in pair]
    assert pair[[4, 1882]].tolist() == [[0, 256], [1276, 1279]]
    trials = packet.load()[0] | return_packet.load()[0]
    for k, (seam, at) in analytic.CASES.items():
        q = deque([seam])
        dist = {seam: 0}
        count = {seam: 1}
        while q:
            e = q.popleft()
            for j, v in enumerate(corners):
                if not v & corners[e]:
                    continue
                if j not in dist:
                    dist[j] = dist[e] + 1
                    count[j] = 0
                    q.append(j)
                if dist[j] == dist[e] + 1:
                    count[j] += count[e]
        other = 1882 if seam == 4 else 4
        assert dist[other] == 14 and count[other] == 367
        t, j = np.nonzero(trials[k]["diff"])
        times = t + 1 + np.array([dist[e] for e in j])
        assert min(times) == at
        tied = sorted(set(j[times == at]))
        assert (
            tied
            == dict(b15=[299, 719, 742, 1297, 1883], b109=[730, 1882], reply=[4])[k]
        )
        assert trials[k]["front"][0, seam] == at
        assert trials[k]["front"][3, seam] > at
        # The graph and physical endpoint tests must select the same edges.
        prefix = "a" if seam == 4 else "b"
        h = 0 if seam == 4 else 1279
        idx = np.flatnonzero((pair == h).any(1)).tolist().index(seam)
        base = trials["base"][prefix + "close"][:, idx]
        delta = trials[k][prefix + "close"][:443, idx] - base
        assert [read.first(delta, v) for v in packet.EPS] == trials[k]["front"][
            :, seam
        ].tolist()
