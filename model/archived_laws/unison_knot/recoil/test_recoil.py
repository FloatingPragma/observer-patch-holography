"""Check delivered measurements, full detector distributions and energy contrasts."""

from pathlib import Path
import json
from math import sqrt
import numpy as np
import pytest

from ...unison_spindle import law as spindle
from ...unison_loom import connection
from ...unison_reply import front
from .. import cross_read, predict
from . import acquire, read, audit, paired, memory


def check(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for name in b:
            check(a[name], b[name])
    elif isinstance(b, list):
        for x, y in zip(a, b, strict=True):
            check(x, y)
    elif isinstance(b, float):
        assert a == pytest.approx(b, rel=1e-9, abs=1e-10)
    else:
        assert a == b


def recheck(module):
    actual = module.report()
    check(actual, json.loads(Path(module.__file__).with_suffix(".json").read_text()))
    return actual


def test_phase_and_clock_sensitivity():
    data = recheck(read)
    assert data["settled"] == 1753
    assert data["phase"]["n"] == 1280
    assert data["phase"]["upper_tail"] < 0.01
    for row in data["work_contrasts"]:
        assert 0 < row["band"][0] < 1 / 15 < row["band"][1]
    for row in data["clock"]["rows"]:
        for (lo, hi), v in zip(row["plus"], row["expected"], strict=True):
            assert lo <= v <= hi and hi - lo == 2**-17
    for row in data["clock"]["contrasts"]:
        lo, hi = row["half_gap_sum"]
        assert lo < 0 < hi
        a, b = row["half_gap_3"]
        if row["p"] == 5 and row["tolerance"] < 1e-8:
            assert a < b < 0
        else:
            assert a < 0 < b


def test_repeat_and_independent_probability_checks():
    r = recheck(audit)
    assert r["original"]["n"] == r["replication"]["n"] == 640
    assert r["original"]["residual_tail"] < 0.002
    assert r["replication"]["residual_tail"] > 0.1
    assert r["probes"] == 240
    for item in r["checks"]:
        assert item["covers"]
        lo, hi = item["minus_ab"]
        assert lo <= item["predicted"] <= hi
        assert hi - lo < 0.00004
    assert audit.residual_tail(640, 0)[0] == pytest.approx(1)


def test_whole_memory():
    row = recheck(memory)
    assert row["historical_phase"] == dict(total=768, same=768)
    assert row["axial"]["same_active"] == row["axial"]["total"] == 96
    assert row["axial"]["same_both"] == 81
    assert row["control"]["active_changes"][1][12] == 2
    assert row["error"] < 1e-9
    for name in ("min_gap", "max_gap"):
        np.testing.assert_allclose(row[name][:2], [1 / 15, -1 / 15], rtol=0, atol=1e-12)
        assert row[name][3] == pytest.approx(-0.05686449, abs=1e-8)


def test_recompute_entire_field_and_detector_law():
    # Use the native incidence and matrix algebra as an independent check
    # of the observer's forecast. No calculated values enter the readings.
    seen = set()
    axial = np.outer(read.AXIS, read.AXIS.conj())
    np.testing.assert_allclose(spindle.G @ axial, 0, atol=1e-12)
    for j, k, control, arm, terminal in paired.load():
        i, t, h = arm
        if j not in seen:
            mesh = connection.Mesh(i)
            m = front.field.layout(i)
            g0, g1 = cross_read.gains(arm)
            angles = (t["lo"] - t["hi"]) / sqrt(12)
            links = np.stack(
                [read.ports.pulse(p, z) for p, z in zip(m.port, angles[0], strict=True)]
            )
            step, e = mesh.step(links, np.zeros_like(links), g0)
            shifts = connection.central(e) - g0
            support = np.flatnonzero((abs(shifts) > 1e-10) & (g1 != 0))
            assert list(support) == [0, 1, 2]
            np.testing.assert_allclose(shifts[support], j / 5, atol=1e-12)
            np.testing.assert_array_equal(g1[support], [-1, -1, 1])
            for matrix in (links, step):
                for obs in (axial, spindle.G):
                    np.testing.assert_allclose(
                        obs @ matrix, matrix @ obs, rtol=0, atol=1e-12
                    )
            step2, e2 = mesh.step(step, e, g1)
            expected = memory.work(connection.central(e), connection.central(e2), g1)
            predicted, change = memory.model(arm)
            np.testing.assert_allclose(predicted, expected, rtol=0, atol=1e-12)

            def energy(u, v):
                loops = mesh.loops(u)
                return np.vdot(v, v).real / 10 + 1.2 * np.sum(
                    1 - loops.trace(axis1=1, axis2=2).real / 5
                )

            assert change == pytest.approx(
                energy(step2, e2) - energy(step, e), abs=1e-12
            )
            seen.add(j)
        # With axial readout the transported sign gate is diagonal in the
        # measured block. Check every sign against the common threshold.
        if not control:
            for tick in (0, 1):
                y = h[tick, h[tick] != 0]
                rng = np.random.default_rng(
                    [acquire.SEED, 638] if tick == 0 else [202612620, 1, 3, k, 1]
                )
                np.testing.assert_array_equal(
                    y, np.where(rng.random(len(y)) < read.AXIAL, 1, -1)
                )
    assert seen == {-1, 1}


def test_operator_control():
    # Noncommutation test on the two pulses. All ranks here are detector checks.
    P = np.outer(read.AXIS, read.AXIS.conj())
    for port in (1, 5):
        U = read.ports.pulse(port, 2 / 15)
        comm = U @ P - P @ U
        assert (np.linalg.norm(comm) < 1e-11) == (port == 1)
        A = U @ read.BASIS
        B = U.conj().T @ read.BASIS

        def Gmean(v):
            return float(np.trace(v.conj().T @ spindle.G @ v).real / 2)

        debit = 2 * Gmean(read.BASIS) - Gmean(A) - Gmean(B)
        predicted = (
            read.population(port, 0.4) + read.population(port, -0.4) - 2 * read.AXIAL
        )
        assert debit == pytest.approx(predicted, abs=1e-12)
        pair = predict.joint({3: A, 12: read.BASIS}, read.PAIRED)
        assert 1 - 2 * np.trace(pair) == pytest.approx(read.quadrature(port, 0.4))
