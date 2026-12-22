"""Check reach from serial appointments, hop distances and independent meters."""

import json

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.special import gammaincc

from ...unison_loom import reader
from ..relay.test_loops import forecast
from ..relay.test_paths import Arm
from . import read


def clocks(info, arm, launch, horizon):
    """Propagate separate Boolean futures in the serial order before each cutoff."""
    r = launch["write"]
    ring = launch["ring"]
    a, b = arm.low, arm.high
    n = arm.start.shape[1]
    graph = np.zeros((n, n), int)
    graph[a, b] = graph[b, a] = 1
    dist = shortest_path(graph, indices=ring, directed=False, unweighted=True)
    single = np.arange(-1, horizon - 1)[:, None] >= dist.max(0)
    rapid = np.zeros_like(single)
    have = np.eye(n, dtype=bool)[ring]
    ballot = info["ballots"]
    ties = sorted(
        range(len(a)),
        key=lambda e: sorted((ballot[a[e]], ballot[b[e]]), reverse=True),
        reverse=True,
    )
    for label in range(r + 1, r + horizon - 1):
        delta = arm.start[label - 1, a] - arm.start[label - 1, b]
        priority = delta * arm.tape["close"][label - 2] - abs(delta) / 2
        for e in sorted(ties, key=priority.__getitem__, reverse=True):
            have[:, a[e]] = have[:, b[e]] = have[:, a[e]] | have[:, b[e]]
        rapid[label + 1 - r] = have.all(0)
    return rapid, single


def check_case(info, tape, arm, launch, horizon, row):
    mesh = reader.layout(info)
    r = launch["write"]
    ring = launch["ring"]
    tag = np.isin(np.arange(mesh.n), ring)
    fast, slow = clocks(info, arm, launch, horizon)
    masks = read.selections(mesh, info, tape["lab"], r, ring, horizon)
    corners = (np.array(info["faces"])[:, :, None] == np.arange(mesh.corners)).any(1)
    x = arm.gain[: r + horizon].copy()
    x[r - 1, tag[arm.low] & tag[arm.high]] = 0
    d = tape["lo"][0] - tape["hi"][0]
    a, b = [forecast(mesh, d, x, r - 1, p["path"]) for p in launch["paths"]]
    block = slice(r, r + horizon)
    y = np.c_[
        tape["rate"][block].reshape(horizon, -1),
        (tape["lo"][block] + tape["hi"][block]) / 2,
    ]
    change = 0
    for label, eligible in zip(read.PANELS, (fast, slow, fast & ~tag, slow & ~tag)):
        edges = eligible[:, arm.low] & eligible[:, arm.high]
        loops = ~((~eligible) @ corners)
        np.testing.assert_array_equal(masks[label][0], loops)
        np.testing.assert_array_equal(masks[label][1], edges)
        use = np.c_[loops.repeat(4, axis=1), edges]
        result = row["panels"][label]
        np.testing.assert_array_equal(result["by_label"], use.sum(1))
        assert use.sum() == result["values"]
        rss = np.array([np.sum((y - m)[use] ** 2) / 3 for m in (a, b)])
        gap = np.linalg.norm((a - b)[use]) / np.sqrt(3)
        score = (rss[1] - rss[0]) / (2 * gap)
        tail = gammaincc(use.sum() / 2, rss / 2)
        for mode in ("actual", "rounded"):
            saved = result[mode]
            change = max(change, abs(score - saved["score"]))
            assert (score > 0) == (saved["score"] > 0)
            assert (abs(score) >= 5) == (abs(saved["score"]) >= 5)
            np.testing.assert_allclose(
                [gap, score, *2 * np.minimum(tail, 1 - tail)],
                [saved["gap"], saved["score"], saved["tail_a"], saved["tail_b"]],
                atol=0.001,
                rtol=0,
            )
    return change


def test_late():
    data = json.loads((read.HERE / "read.json").read_text())
    original = json.loads((read.ROOT.parent / "ambiguous.json").read_text())["quiet"]
    assert (
        data["manifest"]
        == original["manifest"]
        == read.records.booking.digest(read.ROOT / "manifest.json")
    )
    assert data["summary"] == read.totals(data["cases"])
    diffs = []
    controls = 0
    for name, info, tape in read.records.cases(read.ROOT):
        obs = Arm(info, tape)
        for previous, row in zip(
            original["cases"][name]["rows"], data["cases"][name], strict=True
        ):
            launch = previous["launch"]
            assert (row["write"], row["corner"], row["truth"]) == (
                launch["write"],
                launch["corner"],
                previous["truth"],
            )
            if not previous["horizon"]:
                assert not row["panels"]
                continue
            if previous["length"] >= previous["other"] and all(
                not p["border_flips"] for p in launch["paths"]
            ):
                controls += 1
                for key in ("slot_outside", "version_outside"):
                    assert abs(row["panels"][key]["actual"]["score"]) >= 5
            diffs.append(check_case(info, tape, obs, launch, previous["horizon"], row))
    assert len(diffs) == 42 and controls == 9
    print("Largest score change", max(diffs))
