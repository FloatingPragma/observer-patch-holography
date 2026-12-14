"""Native diary replay with no hidden labels supplied to the decoder."""

import json

import numpy as np

from . import diary_pairs as m
from .test_contact_clock import native
from .history_check import compare


def test_native_and_fractional_labels():
    # Independent branch census with rounded integer weights, 4 per visit.
    # A complete outcome and final word have at most one word of origin.
    gates = []
    for step, g in enumerate(native()):
        instr = []
        seen = set()
        for k, w in enumerate(m.d.WORDS):
            x, y = w[1], w[3]
            rows = []
            for j in np.flatnonzero(abs(g[:, k]) > 1e-12):
                end = m.d.WORDS[j]
                left = 2 * (end[2 * step] != x) + (end[1] != x)
                right = 2 * (end[2 + 2 * step] != y) + (end[3] != y)
                event = (x, y, left, right, end[4 * (1 - step)], j)
                assert event not in seen
                seen.add(event)
                chance = 4 * abs(g[j, k]) ** 2
                assert abs(chance - round(chance)) < 1e-12
                rows.append(((left, right), j, round(chance)))
            assert sum(n for _, _, n in rows) == 4
            instr.append(rows)
        gates.append(instr)
    from_native = np.zeros((243, 10, 3), dtype=int)
    for k in range(243):
        paths = [((), k, 1)]
        for step in (0, 1, 0):
            paths = [
                (prev + (codes,), j, p * n)
                for prev, i, p in paths
                for codes, j, n in gates[step][i]
            ]
        for h, _, n in paths:
            from_native[k] += n * m.allocate(h)
    assert np.array_equal(m.table(), from_native)
    # The two apparent possibilities on equality carry a total of zero bits.
    # Check every word, including all-equal and all permitted repetitions.
    den = np.array([8, 3, 3, 2, 3, 3, 2, 4, 2, 2]) * 64
    assert np.array_equal(from_native.sum(axis=-1), np.tile(den, (243, 1)))
    mismatch = np.array([[w[i] != w[j] for i, j in m.PAIRS] for w in m.d.WORDS])
    assert np.array_equal(from_native[:, :, 0], den * (~mismatch))
    for side in (1, 2):
        assert np.array_equal(2 * from_native[:, :, side], den * mismatch)
    # Deterministic "stay" on equality makes meetings colour dependent.
    bad = m.table(stay=True).sum(axis=0)
    assert np.ptp(m.table(stay=True).sum(axis=2)[:, 0]) > 0
    assert bad[4, 0] == bad[4, 1] + bad[4, 2] > 0  # falsely infers zero instead of 1/3


def test_stress_and_invisible_rate_change():
    report = m.read()
    compare(
        report,
        json.loads(m.OUT.read_bytes()),
        ("visit_three", "odd", "energy", "pressure", "pooled_rate_bits"),
    )
    check = json.loads(m.sp.OUT.read_bytes())["trials"]
    rows = report["trials"]
    for name, data in check.items():
        for k in ["odd", "energy", "pressure"]:
            np.testing.assert_allclose(
                np.array(rows[name][k]) / m.UNIT,
                np.array(data[k]) / m.sp.t.c.UNIT,
                rtol=0,
                atol=1.1e-10,
            )
    assert rows["blank"] == rows["control"]
    assert (
        rows["coherent"]["pooled_rate_bits"]
        == rows["erased"]["pooled_rate_bits"]
        == m.UNIT * 3 // 2
    )
    assert rows["coherent"]["pressure"] != rows["erased"]["pressure"]
    assert (
        abs(
            (rows["reference"]["pooled_rate_bits"] - rows["blank"]["pooled_rate_bits"])
            / m.UNIT
            - 17 / 3600
        )
        < 1e-10
    )


def test_same_diaries_disagree_without_stationarity():
    u, v = [np.eye(243)[idx] for idx in m.sp.SWAP[:2]]
    diff = 1j * (u @ v - v @ u) / 2
    assert np.array_equal(diff.diagonal(), np.zeros(243))
    a, b = native()
    # Full launch densities in every common basis have the same diagonal.
    # On an unmeasured copy, the first B sign differs.
    for sign in (-1, 1):
        rho = (np.eye(243) + sign * diff) / 243
        assert np.linalg.eigvalsh(rho).min() > 0
        assert abs(m.law(rho) - 1 / 243).max() < 1e-14
        state = a @ rho @ a.conj().T
        assert abs((1 - np.trace(v @ state).real) / 2 - (3 + sign) / 9) < 1e-13
        assert np.linalg.norm(b @ state @ b.conj().T - rho) > 0.01


def test_minimum_meeting_probability():
    # Exact fourfold transition matrices on unordered pair positions.
    kernels = []
    events = []
    for step in (0, 1):
        t = np.zeros((10, 10), dtype=int)
        for bits in m.CHOICES:
            q = m.exchange(range(5), step, bits)
            for i, (a, b) in enumerate(m.PAIRS):
                t[i, m.PAIRS.index(tuple(sorted((q[a], q[b]))))] += 1
        assert (t.sum(axis=0) == 4).all() and (t.sum(axis=1) == 4).all()
        kernels.append(t)
        events.append(np.array([p in m.pairs(step) for p in m.PAIRS], int))
    a, b = kernels
    assert (a @ b @ events[0]).min() == 2
    assert (a @ b @ a @ events[1]).min() == 8
    assert np.linalg.matrix_power(a @ b, 5).min() > 0
