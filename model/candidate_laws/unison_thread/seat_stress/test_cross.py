"""Audit the crossed loop response and the separation of committed inputs."""

from collections import Counter
from functools import lru_cache
import json
from math import fsum, tan

import numpy as np
import pytest

from model.candidate_laws.chime import memory
from model.candidate_laws.unison import versions
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.seat_stress import cross_run as source

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

STEPS = (0.0, 0.25, -0.25, 1 / 32, -1 / 32, 1 / 256, -1 / 256)
CONTACT = {104, 105, 107, 242}


@lru_cache(maxsize=1)
def archive():
    # The compact prefix does not authenticate itself. Replay the entire law
    # and match all digests and receiver seals before using the prefix.
    cases = json.loads((source.VIEW / "manifest.json").read_bytes())["cases"]
    assert list(cases) == [f"{j}{k}" for j in range(7) for k in range(8)]
    assert len({r["full"] for r in cases.values()}) == 56
    for i, case in enumerate(cases.values()):
        assert case["setting"] == [STEPS[i // 8], i % 8]
        assert case["strict"] == 41
        assert [s["receiver"] for s in case["seals"]] == [0, 319, 104, 105, 107, 242]
        assert len({s["active_sha256"] for s in case["seals"]}) == 1
        for s in case["seals"]:
            assert (
                s["first"] == 0
                and s["last_repair"] == case["writes"] < s["last_receipt"]
            )
            assert s["seal"] == s["last_receipt"] + 1
    rows = list(source.read(replay=True))
    assert len(rows) == 56
    assert all(
        r["header"].tobytes() == rows[0]["header"].tobytes()
        and r["consent"].tolist() == [3, 3, 3, 3]
        for r in rows
    )
    return (
        json.loads(rows[0]["header"].item()),
        rows,
        json.loads((source.HERE / "cross.json").read_bytes()),
    )


def expand(adj, sites):
    return sites | {int(n) for h in sites for n in adj[h]}


def changed_origins(head, a, b):
    # Local payload before V(t,h) imports its neighbours' V(t-1).
    slots = memory.chart(head)[2]
    faces = np.array(head["faces"])
    seen = set()
    imported = set()
    counts = []
    for t in range(3):
        now = set()
        for name in ("word", "sign", "lab", "lo", "hi", "close", "rate"):
            ids = (
                slots
                if name in ("lo", "hi", "close")
                else faces
                if name == "rate"
                else np.arange(320)
            )
            # Positive and negative zero compare equal numerically. Preserve
            # all floating-point bits in this record comparison.
            x, y = (
                np.ascontiguousarray(r[name][t, ids]).view("u1").reshape(320, -1)
                for r in (a, b)
            )
            now.update(np.flatnonzero((x != y).any(1)).tolist())
        seen |= now
        imported = expand(head["neighbors"], imported) | now
        counts.append(len(now))
    return seen, imported, counts


def root(head, r):
    # Check the same support using actual previous-version commitments.
    with versions.active_reads(law.trigger):
        book = versions.Versions(head, r["consent"][0], r["sign"])
        for t in range(3):
            book.repair(
                r["word"][t],
                r["lo"][t],
                r["hi"][t],
                r["rate"][t],
                r["close"][t],
                r["consent"][t + 1],
                r["lab"][t],
            )
    return book.root


def test_version_three_separation():
    head, rows, _ = archive()
    roots = {i: root(head, rows[i]) for i in (1, 3, 17, 19)}

    def support(i, j, counts):
        direct, imported, observed = changed_origins(head, rows[i], rows[j])
        assert observed == counts
        actual = set(np.flatnonzero((roots[i] != roots[j]).any(1)).tolist())
        assert actual == imported == direct
        return actual

    mask = support(1, 3, [0, 0, 3])
    assert mask == support(17, 19, [0, 0, 3]) == {104, 105, 107}
    remote = support(1, 17, [10, 31, 62])
    assert remote == support(3, 19, [10, 31, 62])
    adj = head["neighbors"]
    near = expand(adj, mask)
    assert not near & remote
    assert expand(adj, near) & remote == {109, 111}
    assert np.argwhere(rows[1]["sign"] != rows[3]["sign"]).tolist() == [
        [2, 104],
        [2, 105],
    ]
    assert np.array_equal(rows[1]["sign"], rows[17]["sign"])
    for h in (109, 111):
        slots = memory.chart(head)[2][h]
        for k in ("lo", "hi"):
            assert rows[1][k][2, slots].tobytes() == rows[17][k][2, slots].tobytes()
        assert 471 in slots and 155 in head["faces"][h]
        assert rows[1]["close"][2, 471] != rows[17]["close"][2, 471]
        assert np.all(rows[1]["rate"][2, 155] != rows[17]["rate"][2, 155])


def wilson(r, degree):
    # Sum all corner energies for a single history before differencing.
    return fsum(
        6 * (5.0 - v[0] - v[2]) / (5 * valence)
        for valence, v in zip(degree, r["rate"][3], strict=True)
    )


def test_full_sphere_potential():
    head, rows, report = archive()
    degree = np.bincount(np.ravel(head["faces"]))
    assert Counter(degree.tolist()) == {5: 12, 6: 150}
    energy = np.array([wilson(r, degree) for r in rows]).reshape(7, 8)
    # Signed interaction using mask 3 (no transfer) as the control.
    mixed = (energy[2, 1] - energy[2, 3]) - (energy[0, 1] - energy[0, 3])
    assert abs(mixed + 6.307626383872389e-7) < 1e-12
    assert [int(rows[i]["word"][2, 105, 2]) for i in (1, 3, 17, 19)] == [12, 0, 12, 0]
    assert [int(rows[i]["gain"][2, 310]) for i in (1, 3, 17, 19)] == [1, 0, 1, 0]
    assert len(report["rows"]) == 6
    for j, row in enumerate(report["rows"], 1):
        assert row["d"] == STEPS[j]
        other = rows[8 * j : 8 * j + 8]
        counts = Counter()
        for a, b in zip(rows[:8], other, strict=True):
            pre = a["lo"][0] - a["hi"][0]
            pre[408] *= 1 + STEPS[j]
            np.testing.assert_allclose(pre, b["lo"][0] - b["hi"][0], rtol=0, atol=1e-13)
            np.testing.assert_allclose(
                a["lo"][0] + a["hi"][0], b["lo"][0] + b["hi"][0], rtol=0, atol=1e-13
            )
            direct, imported, _ = changed_origins(head, a, b)
            counts["direct"] += CONTACT.isdisjoint(direct)
            counts["imports"] += CONTACT.isdisjoint(imported)
            for col in ("word", "gain", "lab", "sign"):
                counts[col] += a[col].tobytes() == b[col].tobytes()
            counts["winners"] += np.array_equal(
                a["lo"][:3] > a["hi"][:3], b["lo"][:3] > b["hi"][:3]
            )
        assert dict(counts) == row["matched"]
        if j == 1:
            assert counts["word"] == counts["lab"] == 0
            assert not row["eligible"] and row["result"] is None
            continue
        assert row["eligible"] and set(counts.values()) == {8}
        result = row["result"]
        changes = energy[j] - energy[0]
        np.testing.assert_allclose(
            changes - changes[0], result["mixed"], rtol=0, atol=1e-12
        )
        words = [int(r["word"][2, 105, 2]) for r in other]
        assert words == [40, 12, 30, 0, 40, 10, 28, 0]
        equal, stay, move = (
            np.mean(changes[k]) for k in ([0, 3, 4, 7], [2, 5], [1, 6])
        )
        actual = [stay - equal, move - stay, equal - (stay + move) / 2]
        for name in ("forecast", "measured"):
            np.testing.assert_allclose(
                actual,
                [result[name][k] for k in ("stay", "exchange", "slope")],
                rtol=0,
                atol=1e-12,
            )
        # Imaginary odd differences predict the even real potential change.
        shift = np.array(
            [q["rate"][3] - p["rate"][3] for p, q in zip(rows[:8], other, strict=True)]
        )
        mixed_traces = shift - shift[0]
        assert np.flatnonzero(np.any(mixed_traces != 0, axis=(0, 2))).tolist() == [151]
        odd = (shift[1, 151] - shift[6, 151]) / 2
        signed = (tan(1 / 18) * odd[1] - tan(1 / 12) * odd[3]) / 5
        assert abs(signed - (move - stay)) < 1e-12
        assert abs(signed - result["odd_predicts_exchange"]) < 1e-12


def test_remote_choice_from_earliest_offers():
    head, rows, report = archive()
    edges, _, slots, _ = memory.chart(head)
    adjacent = [set() for _ in range(162)]
    for a, b in edges.tolist():
        adjacent[a].add(b)
        adjacent[b].add(a)

    def within(s, n):
        for _ in range(n):
            s = expand(adjacent, s)
        return s

    local = {v for h in CONTACT for v in head["faces"][h]}
    excluded = within(local, 2) | within({30, 64, 66}, 3)
    ring = within({151}, 3) - excluded
    candidates = [
        e
        for e, ends in enumerate(edges.tolist())
        if excluded.isdisjoint(ends) and not ring.isdisjoint(ends)
    ]
    assert candidates == report["candidates"] == [85, 406, 408]
    # The mask changes three offers on label 3, so the ordinary first
    # opening is available before any tested mask outcome or dose response.
    contrast = abs(rows[0]["lo"][0] - rows[0]["hi"][0])
    assert max(candidates, key=contrast.__getitem__) == 408
    origins = np.flatnonzero((slots == 408).any(axis=1)).tolist()
    assert origins == report["remote_homes"] == [73, 75]
    assert edges[408].tolist() == [97, 116]
    reached = CONTACT
    for hops in range(9):
        if not reached.isdisjoint(origins):
            break
        reached = expand(head["neighbors"], reached)
    assert hops == report["min_home_steps"] == 8 and not reached.isdisjoint(origins)
