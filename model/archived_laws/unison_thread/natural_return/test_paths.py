"""Compare the one-hand reader to a simultaneous full permutation of all hands."""

from collections import Counter
import json

import numpy as np
import pytest

from ...chime import memory, sphere
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_shuttle.current.read import layers
from . import read


def readings(panel):
    if panel == "phase":
        info, tape, *_ = read.run.receive(read.KEYS[panel], 0, read.run.HERE / panel)
    else:
        info, tape, _ = read.window.read()
    # Only orders are required. No hand, analogue field or opening meter.
    prefix, view = read.window.through(info, tape, read.N)
    return prefix, dict(lab=view["lab"])


def independent(info, atlas):
    mesh, left, right, x, y, z = arrangements(info, atlas)
    hands = np.arange(mesh.n)
    at = [hands.copy()]
    meetings = np.zeros(mesh.n, dtype=bool)
    out = {}
    counts = Counter(
        at_opening=int(np.count_nonzero(np.array(info["initial_loads"]) != 1))
    )
    for t in range(len(atlas)):
        cancel = {}
        swapped = np.zeros(mesh.n, dtype=bool)
        for group in layers(mesh, left[t], right[t]):
            kind = (x[t, group] - 1) * (y[t, group] - 1)
            meetings[hands[mesh.pair[group[kind == 1]]]] = True
            for i, j in mesh.pair[group[kind == -1]]:
                cancel[hands[i]] = i
                cancel[hands[j]] = j
            switch = group[
                ((x[t, group] + y[t, group]) % 2 == 1) & (z[t, group] != x[t, group])
            ]
            a, b = mesh.pair[switch].T
            swapped[hands[a]] = True
            swapped[hands[b]] = True
            hands[a], hands[b] = hands[b], hands[a]
        at.append(np.argsort(hands))
        for tag, where in cancel.items():
            counts["releases"] += 1
            counts["ambiguous_releases"] += bool(meetings[tag])
            path = np.array([part[tag] for part in at])
            earlier = np.flatnonzero(path[:-1] == path[-1])
            if len(earlier) and earlier[-1] < t:
                counts["excursions"] += 1
                counts["ambiguous_excursions"] += bool(meetings[tag])
                out[int(tag)] = [int(where), path.tolist(), bool(meetings[tag])]
        yield t + 1, swapped, counts, out


@pytest.mark.parametrize("panel", read.KEYS)
def test_paths(panel):
    full = json.loads((read.HERE / "rows.json").read_bytes())[panel]
    assert full["plan"] == read.run.booking.digest(read.HERE / "PLAN.md")
    info, tape = readings(panel)
    # Above compact readers truncate to the test window after archive verification.
    for k in ["faces", "initial_loads", "neighbors", "records", "records_sha256"]:
        assert k in info
    data = {
        k: info[k]
        for k in ["faces", "initial_loads", "neighbors", "records", "records_sha256"]
    }
    counts, rows = read.routes(data, tape["lab"])
    assert rows == full["rows"] and counts == full["counts"]
    independent_swaps = {}
    for label, swaps, other, separate in independent(info, tape["lab"]):
        independent_swaps[label] = swaps
    for key, value in other.items():
        assert counts[key] == value
    assert counts["at_opening"] == counts["releases"] + counts["censored"]
    assert len(rows) == len(separate)
    slots = memory.chart(info)[2]
    qualified = []
    for row in rows:
        tag = row["origin"]
        cancel, path, amb = separate[tag]
        assert (
            path == row["closes"]
            and amb == row["ambiguous"]
            and cancel == row["cancel"][2]
        )
        ix = max(i for i, v in enumerate(path[:-1]) if v == path[-1])
        assert ix == row["start"]
        holds = []
        for m in range(ix + 2, len(path) - 1):
            if not independent_swaps[m][tag]:
                if not holds or m != holds[-1][-1] + 1:
                    holds.append([])
                holds[-1].append(m)
        assert row["dwell"] == max(holds, key=len, default=[])
        if not holds:
            assert not row["eligible"]
            continue
        eligible = not amb and cancel == row["j"]
        assert eligible == row["eligible"]
        if eligible:
            qualified.append(row)
        if row["launch"]:
            assert row["launch"][0][0] == ix + 1 > 1
        for stamp, edge in row["reply"]:
            assert stamp in row["dwell"] and stamp > 1
            assert edge in slots[row["b"]] and edge not in slots[row["j"]]
        assert len(row["all_reply"]) == 3 * len(row["dwell"])
    assert len(qualified) == 1
    primary = qualified[0]
    assert {r["receiver"] for r in full["receivers"]} == {
        0,
        1279,
        primary["j"],
        primary["b"],
    }
    assert len({r["active_sha256"] for r in full["receivers"]}) == 1
    if panel == "phase":
        assert primary["closes"] == [13, 10, 15, 15, 10]
        assert primary["launch"] == [[2, 626]]
        assert primary["reply"] == [[3, 1688], [3, 1686], [3, 1687]]
    else:
        assert primary["closes"] == [
            1199,
            1197,
            1197,
            1197,
            1197,
            1210,
            1211,
            1210,
            1199,
        ]
        assert not primary["launch"]
        assert primary["reply"] == [[u, e] for u in (2, 3, 4) for e in (938, 939)]


def test_broken_contact():
    info, tape = readings("phase")
    codes = sphere._codes(info).reshape(len(info["faces"]), read.N, 3).copy()
    edges = [
        dict(zip(adj, row, strict=True))
        for adj, row in zip(info["neighbors"], memory.chart(info)[2], strict=True)
    ]
    k = np.flatnonzero(tape["lab"][2, 14] == 15)
    assert len(k) == 1
    codes[14, 2, k[0]] += 1
    with pytest.raises(ValueError, match="mismatched"):
        read.follow(13, -1, codes, tape["lab"], edges)
