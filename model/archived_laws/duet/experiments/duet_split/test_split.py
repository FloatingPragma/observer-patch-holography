"""Check the paid branches, alternative instruments and observer forecasts."""

from copy import deepcopy
from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.duet.quantum.instrument import Branch, pair_branches
from model.candidate_laws.duet.receipts import same
from . import analysis, audit, prediction, read, release, transfer
from .candidate import Split, duet, projectors


def test_port_instrument():
    for port in range(12):
        p = projectors(port)
        np.testing.assert_allclose(p, p.conj().transpose(0, 2, 1), atol=1e-12)
        np.testing.assert_allclose(p @ p, p, atol=1e-12)
        np.testing.assert_allclose(p.sum(0), np.eye(5), atol=1e-12)
        np.testing.assert_allclose(p, projectors(duet.ports.OPPOSITE[port])[::-1], atol=1e-12)
        if port in (0, 1, 5):
            native = duet.FRAME @ p @ duet.FRAME.conj().T
            v = prediction.axes(port)
            np.testing.assert_allclose(
                native[:, :3, :3], v[:, :, None] * v[:, None, :].conj(), atol=1e-12
            )


def test_allocation_and_replay():
    graph = release.apparatus()[0]
    for sign, old, q, k, bit in product((-1, 1), (0, 6), (7, 8), (-1, 0, 1), (0, 1)):
        start = np.ones(20, int)
        start[old] += sign
        sim = Split(start, *graph)
        new = 6 - old
        sim.reserve2[[old, new]] = [8, q]
        sim.hands[old] = np.eye(5)[0]
        sim.energy2 = sim.total()
        op = release.event(sim, [0, 6], bit)
        clone = deepcopy(sim)
        rec, ans = sim.compare(op, Branch([0, 0, k + 1]))
        assert ans[-1]["answer"] == k and ans[-1]["home"] == old
        if q + k < 7:
            assert rec["outcome"] == "insufficient_reserve" and rec["before"] == rec["after"]
        elif bit == int((old < new) == (sign < 0)):
            assert sim.reserve2[[old, new]].tolist() == [q - 1 + k, 7 - k]
            assert sim.load[new] == 1 + sign
        else:
            assert rec["before"] == rec["after"]
        replay = deepcopy(clone)
        assert replay.compare(op, recorded_choices=ans) == (rec, ans)
        np.testing.assert_allclose(sim.hands, replay.hands, atol=1e-12)
        with pytest.raises(ValueError, match="missing split"):
            clone.compare(op, recorded_choices=ans[:-1])


def test_archive_and_blind_score():
    audit.verify()
    for path, digest, run, sample in (
        (
            release.ARCHIVE,
            "bcf79411fdbb1cd008bdfbbb2da2c22961bfbe129c33cba6b14efbb66ad43a51",
            release.one,
            release.keys(),
        ),
        (
            release.EXTRA,
            "13a806a9a8fe5de8028bc812a057bc8f1c776ed887c10d521edf8ec78ed85253",
            release.offset,
            release.extra_keys(),
        ),
        (
            release.OTHER,
            "1a0fbcd45b59646f56902e87a6e2cdb3633732ca309d2529b0c7edd2b17dcdb6",
            release.other,
            release.other_keys(),
        ),
    ):
        pin, rows = read.archive(path)
        assert pin == digest
        contacts = release.apparatus()[0][0].pair.tolist()
        for i, key in enumerate(sample):
            if i % 512 == 0 or i == len(rows) - 1:
                assert run(key) == rows[i]
                stripped = [entry[:5] for entry in rows[i]]
                route = release.OTHER_ROUTE if key[0] == 4 else release.OUT
                assert read.observe(stripped, contacts, route) == read.observe(
                    rows[i], contacts, route
                )


def test_withheld_prediction():
    report = analysis.evaluate()
    assert same(report, json.loads(analysis.RESULT.read_text(encoding="utf-8")))
    assert len(report["phase"]["cover"]) == 2
    (interval,) = report["joint"]["cover"]
    assert interval[0] < duet.BETA < interval[1]
    assert report["binary_gain"] > 100
    for p, seen, radius in report["by_delay_and_total"]:
        assert abs(p - seen) < radius
    delta = np.array(report["clock_expected"]) - report["clock_ready"]
    assert (abs(delta) < report["clock_errors"]).all()
    validation = transfer.evaluate(report)
    assert same(validation, json.loads(transfer.REPORT.read_text(encoding="utf-8")))
    assert validation["gain_over_constant"] > 70 and validation["gain_over_unchanged"] > 280


def test_waiting_series_against_five_level_instrument():
    """Direct sum of the native filter channel, with no phase-step formula."""
    for arm, route, ports, delays in (
        (0, release.OUT, (0, 5), release.DELAYS),
        (4, release.OTHER_ROUTE, (5, 0), release.TIMES),
    ):
        for n in range(3):
            sim, sign, _, _ = release.opening((arm, 0))
            op = release.loop.move(sim, 0, route.holder, sign)
            sim.compare(op, Branch([0, 0, n]))
            v = sim.hands[route.holder]
            state = np.outer(v, v.conj())
            _, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(route.holder))
            hit = np.outer(ready, ready.conj())
            miss = np.outer(wait, wait.conj())
            kernel = sum(hit * miss**j for j in range(60))
            np.testing.assert_allclose(kernel.diagonal(), 1, atol=1e-12, rtol=0)
            for delay in delays:
                body = state * kernel**delay * hit
                measured = np.trace(projectors(ports[1]) @ body, axis1=1, axis2=2).real
                base, cross = prediction.components(n, delay, ports=ports)
                predicted = base + (cross * np.exp(1j * duet.BETA * (delay + 1))).real
                np.testing.assert_allclose(measured, predicted, atol=1e-12, rtol=0)
                if arm == 4 and n == 0 and delay == 68:
                    peer, _ = sim.readiness_amplitudes(sim.store_levels(route.target))
                    np.testing.assert_allclose(
                        peer[4] * measured[1:].sum(), 0.29026484, rtol=0, atol=1e-8
                    )


def test_strict_constraints_without_odd_moves():
    """Port 1 alone tests every single's two block prices on cancellation."""
    graph = release.apparatus()[0]
    covered = set()
    for edge in np.flatnonzero(graph[0].port == 1):
        a, b = graph[0].pair[edge]
        covered.update((a, b))
        for sign, bit in product((-1, 1), (0, 1)):
            loads = np.ones(20, int)
            loads[[a, b]] = 1 + sign, 1 - sign
            sim = Split(loads, *graph)
            op = duet.Opportunity("load", int(edge), bit)
            maps, rec = pair_branches(sim, op)
            assert rec["outcome"] == "strict"
            # For each input pair in the triplet, total all successful
            # Kraus weights and the two final doublet weights separately.
            columns = [0, 1, 5, 6]
            totals = np.zeros((3, len(columns)))
            for key, matrix in maps.items():
                if key[:2] != (0, 0):
                    continue
                weights = abs(matrix[:, columns].reshape(5, 5, -1)) ** 2
                for j, part in enumerate((weights, weights[3:], weights[:, 3:])):
                    totals[j] += part.sum((0, 1))
            conditional = totals[1:] / totals[0]
            np.testing.assert_allclose(
                conditional, [[0.5, 0, 0.5, 0], [0.5, 0.5, 0, 0]], atol=2e-12
            )
    assert covered == set(range(20))


def test_stored_work_and_neutral_clock():
    written, _, _, _ = release.opening((0, 0))
    stop = release.event(written, [0, 1], 0)
    assert written.compare(stop, Branch([0, 0]))[0]["outcome"] == "strict"
    blank = Split(np.ones(20, int), *release.apparatus()[0])
    blank.reserve2[:] = written.reserve2
    blank.hands[:] = written.hands
    blank.energy2 = blank.total()
    assert written.total() - blank.total() == 2
    seen = set()
    for kind, count, bits in (("face", 12, 5), ("load", 30, 2), ("reserve", 30, 2)):
        for index, bit in product(range(count), range(bits)):
            op = duet.Opportunity(kind, index, bit)
            a, p = written.compare(op, Branch([0] * bits))
            b, q = blank.compare(op, Branch([0] * bits))
            seen.add(a["outcome"])
            assert a["outcome"] == b["outcome"] and p == q
            np.testing.assert_array_equal(written.reserve2, blank.reserve2)
            np.testing.assert_allclose(written.hands, blank.hands, atol=1e-12)
            assert written.total() - blank.total() == 2
    assert seen == {"stable", "quiet", "transferred", "empty_reserve"}
