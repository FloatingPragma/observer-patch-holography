"""Whole-sweep absorption certificate and direct, successive native measurements."""

import json

import numpy as np

from . import first_answer as m
from ..row_26.history_check import compare
from ..row_26.test_contact_clock import native
from ..row_26.mechanical import kicks

REC = json.loads(m.OUT.read_bytes())


def test_finite_tail_certificate():
    f, _ = m.w.trials()
    # 4 F has Gaussian integer entries. Square surviving blocks seven times.
    t = 4 * f
    t[m.HIT] = 0
    t[:, m.DARK] = 0
    assert np.array_equal(t, t.round())
    labels = np.array([1, 3, 9, 27, 81]) @ np.sort(m.DIGITS, axis=0)
    assert not t[labels[:, None] != labels].any()
    bound = 0
    for val in np.unique(labels[~m.DARK]):
        keep = labels == val
        z = t[np.ix_(keep, keep)]
        re, im = [u.astype(int).astype(object) for u in (z.real, z.imag)]
        for _ in range(7):
            re, im = re @ re - im @ im, re @ im + im @ re
        bound += int((re**2 + im**2).sum())
    assert 15 * 16**128 < 1000 * bound < 16 * 16**128
    assert m.HORIZON == 512
    assert 256 * 0.016**4 / (1 - 0.016) < 0.000018


def test_native_first_answers():
    # No frame twirl or backwards propagation. Try the two sends on the
    # coherent preparation, independently keeping all twelve orientations.
    a, b = native()
    psi = m.pair.launch()[0]
    reduced = np.trace(psi.reshape(3, 3, 27, 3, 3, 27), axis1=1, axis2=4)
    for name in ("tag", "negative"):
        result = np.zeros(3)
        for ray, (_, pulse) in kicks():
            if name == "tag":
                s = np.einsum("acdf,be->abcdef", reduced, ray).reshape(243, 243)
            else:
                op = np.kron(np.eye(3), np.kron(pulse, np.eye(27)))
                s = op @ psi @ op.conj().T
            p = np.kron(ray, np.eye(81))
            miss = np.eye(243) - p
            for j in range(3):
                s = a @ s @ a.conj().T
                result[j] += np.vdot(p, s).real / 12
                s = miss @ s @ miss
                s = b @ s @ b.conj().T
        ideal = np.array(REC["arms"]["psi"]["sends"][name][:3]) / m.UNIT
        assert abs(result - ideal).max() < 6e-11


def test_equal_source_and_timing_controls():
    compare(m.read(), REC, ("outer_inner", "tag", "blank", "negative", "positive"))
    rows = REC["arms"]
    delay = {}
    contrast = {}
    for name, row in rows.items():
        trials = {k: np.array(a) / m.UNIT for k, a in row["sends"].items()}
        tag = trials["tag"]
        assert abs(tag[0] - 2 / 3) < 1e-10
        assert abs(trials["blank"][0] - 1 / 3) < 1e-10
        assert tag[3] < 1e-7
        delay[name] = 1 + 1024 * tag[-1]
        contrast[name] = 1024 * (trials["negative"][-1] - trials["positive"][-1])
    for key in ("conjugate", "psi"):
        assert rows[key]["outer_inner"] == [3333333333, 6666666667]
    assert rows["uniform"]["outer_inner"] == rows["reference"]["outer_inner"]
    # The two matched directions are 1/16 psi + 15/16 of either reference.
    a = (delay["psi"] - delay["reference"]) / 16
    b = a + 15 * (delay["uniform"] - delay["reference"]) / 16
    err = 1024 * (1e-6 + 1e-10) + 0.000018
    assert a + 2 * err < -0.009 and b - 2 * err > 0.008
    assert delay["psi"] - delay["conjugate"] - 2 * err > 0.134
    assert delay["Y"] - delay["odd"] + 2 * err < -0.234
    assert contrast["Y"] - contrast["odd"] - 4 * err > 0.132
    assert contrast["psi"] - contrast["reference"] + 4 * err < -0.36
    # At very short horizons, same measured source, first two bins identical.
    a, b = [np.array(rows[k]["sends"]["tag"]) / m.UNIT for k in ("psi", "conjugate")]
    assert np.array_equal(a[:2], b[:2])
    assert b[2] - a[2] > 0.01353


def test_all_signs_and_single_terminal_read():
    """Integer recurrence on all five-site permutations after the reset."""
    from itertools import permutations

    _, x, y = m.w.contact_clock.c.score_clock.launches()
    # psi minus its conjugate is i sqrt(11)/60 times this antisymmetric matrix.
    delta = np.outer(y, x) - np.outer(x, y)
    reduced = np.trace(delta.reshape(3, 3, 27, 3, 3, 27), axis1=1, axis2=4)
    mean = np.einsum("acdf,be->abcdef", reduced, np.eye(3, dtype=int)).reshape(243, 243)
    # For sign expectations the tag averages to I/3. Suppress this denominator.
    grid = m.pair.GRID
    ids = [grid.transpose(p).ravel() for p in permutations(range(5))]
    index = {tuple(idx): j for j, idx in enumerate(ids)}
    pairs = [
        index[tuple(grid.swapaxes(a, b).ravel())] for a in range(5) for b in range(a)
    ]
    left = np.array([[index[tuple(idx[s])] for idx in ids] for s in m.pair.SWAP])
    right = np.array([[index[tuple(s[idx])] for idx in ids] for s in m.pair.SWAP])
    r = np.array([int(np.trace(mean[idx])) for idx in ids], dtype=object)
    assert max(map(abs, r)) > 0

    def step(vec, k):
        q, v = vec
        lft, rgt = left[k], right[k]
        both = lft[rgt]
        return q + q[both] + v[lft] - v[rgt], v + v[both] + q[rgt] - q[lft]

    current = r, 0 * r
    for _ in range(120):
        for start in [0, 1]:
            for cand in [current] + [step(current, j) for j in range(4)]:
                assert all(not part[pairs].any() for part in cand)
            current = step(step(current, start), start + 2)

    # Keep the ray known at the single-stop receiver. Exact two-copy moment
    # sum_{a,b} E_ab x E_ba plus I x I, divided by 12.
    # Delta has zero trace, so only matrix units contribute to this difference.
    raw = np.zeros(5, complex)
    for e in np.eye(9, dtype=int).reshape(9, 3, 3):
        data = (
            np.einsum("acdf,be->abcdef", reduced, e).reshape(243, 243).astype(complex)
        )
        for n in range(5):
            for idx in m.pair.SWAP[n % 2 :: 2]:
                data = data + 1j * data[idx]
                data = data - 1j * data[:, idx]
            raw[n] += np.einsum("ab,bjaj->", e.T, data.reshape(3, 81, 3, 81))
    assert not raw[:4].any()
    assert 1j * raw[4] * 256 == -60 * 12 * 4**5
