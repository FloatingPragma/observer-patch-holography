"""Reference all-pairs timing, malformed histories and ragged joins."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import peers, ranges


def fixture(folder, corrupt=None):
    # Two local tripods, with equal routes from 7 via 1 and 2.
    graph = [
        [1, 2, 3],
        [0, 7],
        [0, 7],
        [0, 8],
        [5, 6, 8],
        [4, 9],
        [4, 10],
        [1, 2],
        [3, 4],
        [5],
        [6],
    ]
    n = len(graph)
    k = np.array([*ranges.IDS, 11, 12, 13, 14], dtype=np.uint64)
    d = np.full((n, n), n)
    np.fill_diagonal(d, 0)
    for i, row in enumerate(graph):
        d[i, row] = 1
    for i in range(n):
        d = np.minimum(d, d[:, i, None] + d[None, i, :])
    for i, owner in enumerate(ranges.IDS):
        t = d[i].copy()
        slot = d[graph[i]].argmin(axis=0)
        slot[i] = 3
        load = np.arange(n) % 3
        if i == 0 and corrupt == "tie":
            slot[7] = 1
        if i == 4 and corrupt == "missing":
            slot[8] = 0
        if i == 2 and corrupt == "load":
            load[8] = 0
        raw = np.empty(n, dtype=peers.FIELDS)
        raw["key"] = k
        raw["step"] = t
        raw["code"] = 4 * slot + load
        raw[k.argsort()].tofile(folder / f"{owner}.bin")
        hist = np.zeros((t.max() + 1, 13), dtype=int)
        hist[:, 0] = np.arange(len(hist))
        np.add.at(hist, (t, 1 + 3 * slot + load), 1)
        np.savetxt(folder / f"{owner}.tsv", hist, fmt="%d")
        np.savetxt(
            folder / f"{owner}.csv",
            np.column_stack([np.full(n, owner), k.astype(np.int64), t, slot, load])[:7],
            delimiter=",",
            fmt="%d",
        )
    peers.run(folder)
    return d


def test_records(tmp_path):
    d = fixture(tmp_path)
    r = ranges.read(tmp_path)
    assert r["shared_origins"] == 11
    assert r["external_origins"] == 4
    assert r["joint_range_bounds"] == [3, 3]
    assert r["direct_exchange"] == d[0, 4] == 3
    assert (
        sum(a["reversed_priority_disagreements"] for a in r["thirds"] if a["origins"])
        == 1
    )
    assert r["thirds"][0]["witnesses"]["tie"]["origin"] == 11
    assert r["thirds"][0]["witnesses"]["tie"]["arrivals"] == d[:7, 7].tolist()
    assert r["thirds"][0]["ingress_joint"] == [[0, 0, 1], [0, 0, 0], [0, 0, 1]]
    assert r["thirds"][0]["worst_same_tick"] == dict(
        observer_0=2, other=[1, 5], origins=[12, 11], minimax_ticks=2
    )
    assert [h["cutoff"] for h in r["earliest_resolution"].values()] == [2, 5, 6]
    assert r["thirds"][0]["same_origin_dependencies"] == dict(
        observer_0_before_B=1, B_before_observer_0=0, incomparable=1
    )
    # Damage a compressed member after authentication was recorded.
    f = tmp_path / f"{ranges.IDS[4]}.npz"
    f.write_bytes(f.read_bytes() + b"!")
    with pytest.raises(ValueError, match="journal hash"):
        ranges.read(tmp_path)


@pytest.mark.parametrize(
    "fault,reason",
    [
        ("tie", "central prediction"),
        ("missing", "second receiver prediction"),
        ("load", "different load"),
    ],
)
def test_controls(tmp_path, fault, reason):
    fixture(tmp_path, fault)
    with pytest.raises(ValueError, match=reason):
        ranges.read(tmp_path)


def test_misaligned():
    rng = np.random.default_rng(14)
    expected = set(range(1500))

    def chunks(keys, n):
        for j in range(0, len(keys), n):
            a = keys[j : j + n]
            yield a, a + n, a * n

    streams = []
    for j in range(1, 8):
        selected = np.flatnonzero(rng.random(1500) > 0.15)
        expected.intersection_update(selected)
        streams.append(chunks(selected.astype(np.uint64), 11 * j))
    actual = []
    for k, t, c in ranges.matched(streams):
        actual.extend(k)
        for j in range(7):
            np.testing.assert_array_equal(t[j], k + 11 * (j + 1))
            np.testing.assert_array_equal(c[j], k * 11 * (j + 1))
    assert actual == sorted(expected)


def test_home_hash(tmp_path):
    fixture(tmp_path)
    doc = tmp_path / "exchanges.json"
    doc.write_text(json.dumps(json.loads(doc.read_bytes())))
    with pytest.raises(ValueError, match="exchange hash"):
        ranges.read(tmp_path)


def test_all_ancestors(tmp_path):
    # Propagate labelled dependencies through the full graph, then restrict
    # to panel events. Paths through off-panel stations still count.
    d = fixture(tmp_path)
    depths = d[:7].max(axis=1).tolist()
    events = [(i, t) for i, h in enumerate(depths) for t in range(h + 1)]
    ancestors = {(i, 0): set() for i in range(len(d))}
    for t in range(1, max(depths) + 1):
        for i in range(len(d)):
            prior = {(int(j), t - 1) for j in np.flatnonzero(d[i] <= 1)}
            ancestors[i, t] = prior.union(*(ancestors[e] for e in prior))
    expected = np.zeros((7, 7), dtype=int)
    for i, t in events:
        for j, s in events:
            if (i, t) in ancestors[j, s]:
                expected[i, j] += 1
    r = ranges.dependence(d[:7, :7], depths)
    assert r["three_separate_arms"]
    assert r["events"] == len(events)
    assert r["ancestor_pairs"] == expected.tolist()
    assert r["incomparable"] == len(events) * (len(events) - 1) // 2 - expected.sum()


def test_decoded_digest(tmp_path):
    fixture(tmp_path)
    f = tmp_path / "histories.json"
    report = json.loads(f.read_bytes())
    report["records"][2]["raw_origin_rows_sha256"] = "0" * 64
    f.write_text(json.dumps(report))
    with pytest.raises(ValueError, match="decoded journal hash"):
        ranges.read(tmp_path)


def test_resolution_not_guaranteed():
    b = ranges.Budget(20)
    b.add(np.array([3, 5]), np.array([1, 3]), np.array([7, 9]))
    assert b.resolution(4) is None


def test_limits_across_blocks():
    first, last = ranges.Limits(5), ranges.Limits(5)
    a = np.array([1, 1, 2, 3, 3, 4])
    for i, part in enumerate([[3, 4, 5, 4, 3, 5], [3, 7, 6, 2, 3, 4]]):
        k = np.arange(i * 10, i * 10 + len(a), dtype=np.uint64)
        first.add(k, a, np.array(part))
        last.add(k, a, -np.array(part))
    assert first.origin[1:5].tolist() == [0, 2, 13, 15]
    assert last.origin[1:5].tolist() == [11, 12, 3, 5]
    assert (-last.value - first.value)[1:5].tolist() == [4, 1, 2, 1]


def test_registered_order():
    from . import ranges_space as witness

    panel = json.loads(Path(ranges.__file__).with_suffix(".json").read_bytes())
    r = witness.check(panel)
    assert (
        r["seven_only_min_static_spatial_dimension"] == 2 and r["with_extra_home"] == 3
    )
    d = panel["direct_records"]
    lower, upper = panel["joint_range_bounds"]
    assert lower < upper == d[0][4]
    assert d[0][6] - d[4][6] == upper
    assert sum(panel["thirds"][0]["witnesses"]["upper"]["arrivals"][::4]) == upper
    assert panel["external_origins"] == sum(
        r["same_origin_dependencies"]["incomparable"] for r in panel["thirds"]
    )
    # Confirm exact cone inclusions independently, using squares only.
    for i, p in enumerate(witness.SPACE):

        def squared(q):
            return sum((x - y) ** 2 for x, y in zip(p, q, strict=True))

        for j, q in enumerate(witness.SPACE):
            if i != j:
                assert (1000 * (d[i][j] - 1)) ** 2 < squared(q) <= (1000 * d[i][j]) ** 2
        k = panel["extra_home"]["arrivals"][i] - witness.EMISSION
        assert (1000 * (k - 1)) ** 2 < squared(witness.HOME) <= (1000 * k) ** 2
    panel["extra_home"]["arrivals"][2] -= 1
    with pytest.raises(ValueError, match="external arrival"):
        witness.check(panel)


def test_extended_order_exclusion():
    from . import ranges_limit as proof

    ref = json.loads(proof.PANEL.read_bytes())
    samples = json.loads(proof.RECORD.read_bytes())
    assert proof.check(samples, ref)["maximum_in_thousandths"] == 983
    # A short history lacks C's later count bracket for B.
    ref["productive_ticks"][0] = 12000
    with pytest.raises(ValueError, match="B bracket"):
        proof.check(samples, ref)
    ref = json.loads(proof.PANEL.read_bytes())
    # The nominal readings agree on the C report and initial loads,
    # but advancing one N3 arrival would lose the decisive timing split.
    samples["receipts"][1]["arrivals"][3] -= 1
    with pytest.raises(ValueError, match="timing split"):
        proof.check(samples, ref)
