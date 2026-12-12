"""Check directly in raw fields and by ordered pointer histories."""

import json
from fractions import Fraction as F
from math import pi

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_04.source_resolve import (
    resolve as r,
)


def receipt():
    return json.loads((r.HERE / "result.json").read_bytes())


def weights():
    data = receipt()
    return np.array([int(x) / int(data["normalizer"]) for x in data["weights"]])


def test_exact_current_and_filter():
    # All 105 seam and 27 flux basis kicks at once, independent of modal solver.
    t, c, a, D, _, _ = r.src.chart(1)
    M, N = c.shape
    e = t.seams.index(r.local.PAIR)
    E = np.eye(M + N)[:M].copy()
    phi = np.eye(M + N)[M:].copy()
    track = []
    for k in range(105):
        if not k % 2:
            track.append(E[e].copy())
        phi -= c.T @ E / 3
        E += c @ (phi / a[:, None]) / 3
    p = np.array(r.potentials(t, D), float)
    expected = np.r_[D.T @ p, np.zeros(N)]
    w = weights()
    np.testing.assert_allclose(w @ track, expected, atol=1e-13, rtol=0)
    w[26] = 0
    assert np.linalg.norm(w @ track / w.sum() - expected) > 0.001


def test_all_labels_and_pointer_return():
    t, c, a, D, _, _ = r.src.chart(1)
    f = r.local.Field(c.toarray(), a, t.seams, 1)
    e = t.seams.index(r.local.PAIR)
    # Independent electrostatic solution. The first two DC readings calibrate
    # the spacing, and all other values are predicted without that solve.
    data = receipt()
    low, step = F(data["steady"][0]), F(data["spacing"])
    field = (D.T @ np.linalg.pinv((D @ D.T).toarray()))[e]
    values = field[list(r.LEAVES)].sum() - 3 * field
    active = sorted(
        set(x for j, edge in enumerate(t.seams) if c.getrow(j).nnz for x in edge)
    )
    gap, i, j = min(
        (abs(values[x] - values[y]), x, y) for x in active for y in active if x < y
    )
    assert (i, j) == tuple(data["closest"][1:])
    assert abs(gap - float(F(data["closest"][0]))) < 1e-12
    rng = np.random.default_rng(613)
    start = rng.normal(size=26) + 1j * rng.normal(size=26)
    sampler = f.field[e] * f.phase[None, :] ** (2 * np.arange(53)[:, None])
    table = set()
    for line in data["bits"]:
        x, y = line["source"]
        bits = []
        for v in values[[x, x, y]]:
            gain, offset = r.setting(low, step, bits)
            phases = []
            for z in [1, -1]:
                arg = -z * gain * (v - float(offset)) / 2
                current = start.copy()
                for weight, row in zip(weights(), sampler, strict=True):
                    kick = -1j * z * gain / 2 * weight * row.conjugate()
                    arg += np.vdot(current, kick).imag
                    current += kick
                assert np.linalg.norm(current - start) < 1e-10
                phases.append(arg)
            sign = np.cos(phases[0] - phases[1])
            assert abs(abs(sign) - 1) < 1e-9
            bits.append(int(sign < 0))
        assert bits == line["bits"] and r.decode(bits) == [x, y]
        table.add(tuple(bits))
    assert len(table) == 6 and len({(x, y) for x, y, _ in table}) == 4
    # Deliberately miscalibrate DC zero by one rung, flipping the first bit.
    assert np.cos(pi / float(step) * (values[4] - float(low + step))) < -0.9999


def test_collision_real_step():
    t, c, a, D, _, _ = r.src.chart(1)
    e = t.seams.index(r.local.PAIR)

    def records(x, y, guards):
        q = np.zeros(80)
        q[guards] = 1
        q[x] = -3
        E = D.T @ np.linalg.lstsq((D @ D.T).toarray(), q, rcond=None)[0]
        j = t.seams.index(tuple(sorted((x, y))))
        impulse = 3 if x < y else -3
        phi = np.zeros(len(a))
        vals = []
        for k in range(400):
            # A sharp one-step visit. Remove, wait, then exchange.
            if k in [0, 1, 200]:
                E[j] += (-1 if k == 1 else 1) * impulse
            vals.append(E[e])
            phi -= c.T @ E / 3
            E += c @ (phi / a) / 3
        return np.array(vals)

    x, y = [records(*z["source"], z["guards"]) for z in receipt()["collision"]]
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)
    assert np.ptp(x) > 0.01
    x, y = [records(*z["source"], list(r.LEAVES)) for z in receipt()["collision"]]
    assert np.min(abs(x - y)) > 0.006


def test_receipt():
    assert r.run() == receipt()
