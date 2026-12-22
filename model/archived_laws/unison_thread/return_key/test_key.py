"""Replay the selection, reverse the isolation paths, and read the meters independently."""

import json
from math import exp, log, log1p

import numpy as np
import pytest

from ...chime import memory, sphere
from ...unison_weave.transport import face
from . import packet, read

REPORT = json.loads((packet.HERE / "results.json").read_bytes())


def check_cones(data, peers):
    # Forward single/single service is descending lexicographic ballot.
    # Walk each cone backwards from a candidate arrival along increasing keys.
    ranks = data["ballot"].tolist()
    graph = [
        [(j, tuple(sorted((ranks[h], ranks[j]), reverse=True))) for j in row]
        for h, row in enumerate(peers)
    ]
    loads = data["words"][:, :, 2] // 3 % 3
    for t, a, b, q, ctl in data["rows"].tolist():
        start = loads[t - 1]
        assert start[b] == 1 + q and start[a] == 1
        for root in peers[b]:
            assert start[root] == 1
            pending = [(root, (-1, -1))]
            visited = {}
            while pending:
                h, cut = pending.pop()
                if h in visited and visited[h] <= cut:
                    continue
                visited[h] = cut
                for j, key in graph[h]:
                    if start[j] != 1:
                        assert h == root and j == b
                    elif key > cut:
                        pending.append((j, key))


def test_reverse_and_reselect():
    peers = sphere.adjacency(sphere.sphere(3).tolist())
    counts = json.loads((packet.VIEW / "hashes.json").read_bytes())["cases"]
    for key, data in packet.load():
        rows, stats = packet.select(data["words"], data["ballot"], data["moving"])
        np.testing.assert_array_equal(rows, data["rows"])
        assert stats == counts[key]["stages"]
        check_cones(data, peers)


def test_incident_forecasts():
    faces = sphere.sphere(3).tolist()
    near = sphere.adjacency(faces)
    info = dict(faces=faces, neighbors=near)
    edges, _, slots, _ = memory.chart(info)
    peers = np.take_along_axis(np.array(near), slots.argsort(1), axis=1)
    loop = np.zeros((len(faces), 3, 3))
    for v in range(edges.max() + 1):
        route = face(info, v)
        for a, b in route:
            # Entering terms at b have positive orientation, leaving at a negative.
            for h, j, sign in ((a, b, -1), (b, a, 1)):
                k = peers[h].tolist().index(j)
                loop[h, k, faces[h].index(v)] = 2 * sign / len(route)
    for key, d in packet.load():
        p = read.predictions(d)
        rows = d["rows"].tolist()
        corners = set()
        controls = set()
        independent = []
        for i, (t, a, b, q, ctl) in enumerate(rows):
            assert (t, ctl) not in controls
            controls.add((t, ctl))
            for v in faces[b]:
                assert (t, v) not in corners
                corners.add((t, v))
            local = d["words"][t, a, d["sender"][i].tolist().index(b)]
            assert local in ([28, 30, 40] if q < 0 else [52, 50, 40])
            assert p["held"][i] == (local != 40)
            assert p["back"][i] == (local in (28, 52))
            angle = d["lo"][i] - d["hi"][i]
            j = peers[b].tolist().index(a)
            assert p["favourable"][i] == (q * (b - a) * angle[j] > 0)
            keys = []
            for j, c in enumerate(peers[b]):
                if c == a:
                    continue
                word = int(d["words"][t - 1, b, d["before"][i].tolist().index(c)])
                delta = word // 3 % 3 - word // 27
                impulse = loop[b, j] @ (d["loop"][i] @ [0.4, -0.6])
                measured = (d["close"][i, j] - d["opened"][i, j]) * (1 if c > b else -1)
                keys.append(int(np.sign(q * (measured - delta - impulse))))
            independent.append(keys)
        np.testing.assert_array_equal(p["signs"], independent)
        if key == "L3-1663001":
            assert rows[0][:4] == [3, 801, 812, 1]
            assert independent[0] == [-1, -1] and p["back"][0]


def test_evidence_and_controls():
    values = read.report()
    assert values["packets"] == REPORT["packets"]
    for item in ("all", "home0", "double", "vacancy"):
        actual = values[item]
        for k in ("presentation", "material", "zero_priority", "early", "later"):
            row = actual[k]
            assert row == pytest.approx(REPORT[item][k], abs=1e-10, rel=0)
            c, w = row["correct"], row["wrong"]
            assert c + w + row["split"] == row["n"]
            factors = [
                exp(c * log1p(b) + w * log1p(-b))
                for b in [0.01, 0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8]
            ]
            assert log(sum(factors) / 8) == pytest.approx(row["log_e"], abs=1e-9)
    assert values["all"]["material"]["n"] == 6166
    assert values["all"]["returned"] == 4012
    for k in ("material", "presentation"):
        assert values["all"][k]["log_e"] > log(1000) > values["home0"][k]["log_e"]
    for k in ("early", "zero_priority"):
        assert values["all"][k]["log_e"] < 0
