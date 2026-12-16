"""Compare the reduced encounter with the native register, including its next switches."""

import json
from itertools import pairwise

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import Sector
from . import meeting_price as p


def lower(rates):
    a, b, c, d = rates
    centre = (a + b) / 2
    return centre - np.linalg.norm([a - centre, c - centre, d - centre])


def test_low_pair():
    actual, saved = p.report(), json.loads(p.OUT.read_bytes())
    for side, minimum in (("N", 1.59e-5), ("P", 1.13e-5)):
        record = saved.pop(side)
        for key, rates in actual.pop(side).items():
            tol = 1e-8 * p.UNIT if key.startswith("pass") else 1e-13
            np.testing.assert_allclose(rates, record[key], atol=tol, rtol=0)
        f, e = (np.array(record[key]) / p.UNIT for key in ("pass", "pass_and_even"))
        assert lower(f) > minimum + 4e-8
        assert lower(e - 0.13 * f) > 4e-8 * 1.13
        assert lower(0.49 * f - e) > 4e-8 * 1.49
        assert 0 < record["excess_C10"] < 0.05 * 0.13 * 2 * p.f.RATE
        assert 0.21 < record["excess_D11"] < 0.211
    assert saved == actual


def test_remaining_turns_match():
    _, slots = p.f.guide.three_returns.chart()
    for lo, hi, shift in ((390, 396, -18), (401, 404, 0), (409, 414, 18)):
        for t in (2, 3, 4):
            possible = np.arange(lo - 1, hi + 1)
            active = possible[slots[possible] == t]
            np.testing.assert_array_equal(
                active, possible[slots[possible + shift] == t]
            )
            if len(active):
                lo, hi = min(lo, active[0]), max(hi, active[-1] + 1)
            assert hi < 406 or lo > 408
            assert hi + shift < 406 or lo + shift > 426


@pytest.mark.parametrize("weak,e", [(4, 1), (5, -2)])
def test_incoming_colour(weak, e):
    # Every input with the two different positive colours in 402…406.
    _, slots = p.f.guide.three_returns.chart()
    block = Sector(
        list(pairwise(range(401, 408))),
        dict(zip(range(401, 408), (0, 1, weak, 2, 0, 0, 0), strict=True)),
        [-1, 0, e - 1, e, e, e],
    )
    w = np.asarray(block.words)
    source = np.flatnonzero((w[:, 0] == 0) & (w[:, 6] == 0))
    assert len(source) == 60
    init = np.eye(len(w), dtype=complex)[:, source]
    full, small = init, init
    for i in range(8):
        t = i % 7 + 1
        links = np.flatnonzero(slots[401:407] == t)
        for which, v in enumerate((full, small)):
            h = block._generator(
                links if not which else [k for k in links if k in (2, 3, 4)]
            )
            new = expm_multiply(-1j * csr_matrix(h), v)
            if which:
                small = new
            else:
                full = new
    for tag in (1, 2):
        a = full[(w[:, 6] == tag) & (w[:, 5] == 0) & (w[:, 4] == 0)]
        b = small[(w[:, 5] == tag) & (w[:, 4] == 0)]
        np.testing.assert_allclose(
            a.conj().T @ a, p.hop(1 - 2 * e) * (b.conj().T @ b), atol=1e-12, rtol=0
        )


@pytest.mark.parametrize("side,e", [("N", 1), ("P", -2)])
def test_two_successive_switches(side, e):
    # Turn on actual links at B9, C10, D11. Only the right wide tip has a third turn.
    _, slots = p.f.guide.three_returns.chart()

    def read(start, labels, cuts, sign=None):
        positions = range(start, start + len(labels))
        s = Sector(
            list(pairwise(positions)), dict(zip(positions, labels, strict=True)), cuts
        )
        v = s.launch()
        if sign is not None:
            v = (v + sign * v[s.swaps[1]]) / np.sqrt(2)
        answers = []
        for k in (2, 3, 4):
            links = np.flatnonzero(slots[start : start + len(cuts)] == k)
            answers.append(s.work(v, links)["total"] / 6 - s.electric[0])
            v = expm(-1j * s._generator(links)) @ v
        return np.array(answers)

    wide = read(406, [0, 1, 0], [e - 1, e]) + read(423, [0, 0, 0, 2], [e, e, e])
    record = json.loads(p.OUT.read_bytes())[side]
    for sign in (-1, 1, None):
        diff = wide - read(406, [0, 1, 2], [e - 1, e], sign)
        np.testing.assert_allclose(
            diff,
            [(1 + (sign or 0)) * p.f.RATE, record["excess_C10"], record["excess_D11"]],
            atol=1e-13,
            rtol=0,
        )
