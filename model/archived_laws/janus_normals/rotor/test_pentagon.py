"""Audit the local geometry, directional memory and physical prefix order."""
from itertools import product
from multiprocessing import Pool
import os

import numpy as np
import pytest

from . import feedback, pentagon, pentagon_kernel as kernel, retain
from .. import law
from ...janus import network


def test_minimum():
    for n in range(1, 6):
        choices = [(a, b, n-a-b) for a in range(n+1) for b in range(n+1-a)]
        valid = []
        for pos, neg in product(choices, repeat=2):
            a, b, c = pos
            x, y, z = neg
            # Projections on the same side of the axis, times 5n,
            # represented as pairs in the basis (1, sqrt(5)).
            h, k, f, g = 2*a+2*b-3*c, a-b, 2*x+2*y-3*z, x-y
            if (h-f+k+g, h+f+5*(k-g)) == (0, 10*n):
                valid.append((pos, neg))
        if n < 5:
            assert not valid
        else:
            assert valid == [((4, 0, 1), (0, 4, 1)), ((4, 1, 0), (1, 4, 0))]


def test_prior_and_oblique_block():
    # Build probabilities with the actual sign tables independently of
    # the analytic projections and the sampler's random number streams.
    v = law.V
    for u in law.PORTS:
        z = v@v[u]
        prior = (1+z)/12
        requests = np.zeros((12, 6))
        lines = feedback.lines(u)
        for r in law.PORTS:
            ring = kernel.pentagon(u, r)
            if len(ring) == 1:
                requests[r, 0] = 1
                continue
            assert len(set(ring)) == 5 and ring[0] == r
            for i, j in zip(ring, ring[1:]+ring[:1]):
                assert v[i]@v[j] > 0 and np.cross(v[i], v[u])@v[j] > .1
            offsets = (0, 0, 1, 1, 3) if z[r] > 0 else (2, 2, 4, 4, 3)
            for choice in offsets:
                q = network.pole(ring[choice], 1 if z[r] > 0 else -1)
                requests[r, lines.index(q)] += .2
        step = feedback.transition(u, requests)
        assert np.min(step) > -1e-12
        assert np.max(abs(step.sum(axis=1)-1)) < 1e-12
        assert np.max(abs(prior@step-prior)) < 1e-12
        assert np.max(abs(prior@requests-1/6)) < 1e-12
        # The full verdict conditional on every question, then split
        # each verdict equally into its two report pairs by symmetry.
        assert np.max(abs(prior@(requests*feedback.projections(u)[:, lines])-z[lines]/6)) < 1e-12
        oblique = abs(z) < .99
        block = step[oblique][:, oblique]
        assert np.linalg.matrix_power(block, 3).min() > .001
        signs = np.sign(z[oblique])
        assert np.max(abs(block@signs-(4/np.sqrt(5)+signs)/5)) < 1e-12


def test_prefix_order(monkeypatch):
    transport = network.transmit
    ask = kernel.ask
    pulses, events = [], []

    def sent(level, a, b, payload):
        pulses.append((a, b, payload))
        return transport(level, a, b, payload)

    def choose(h, first, middle, **kw):
        events.append((h, first, middle, len(pulses)))
        return ask(h, first, middle, **kw)

    monkeypatch.setattr(network, "transmit", sent)
    monkeypatch.setattr(kernel, "ask", choose)
    for level, seed, control in product((0, 1), range(3), (False, True)):
        pulses.clear()
        events.clear()
        _, _, book = kernel.independent((level, seed), control=control)
        assert len(pulses) == 21*len(book)
        assert sorted(h for h, *_ in events) == list(range(len(book)))
        sources = retain.records()[level]["sources"]
        for h, first, middle, n in events:
            j, dest, (q, one) = pulses[n]
            assert (dest, q, one) == (h, book[h][2][0], 1)
            assert pulses[n-6:n] == [(h, j, (axis, sign)) for axis, w, x, y in book[h][:2]
                                      for sign in (x, y, w)]
            i = sources[h]
            assert i in (j, h)
            for page, data in zip((first, middle), (book[i][0], book[h][1])):
                assert [page.q, page.w, page.x, page.y] == data


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_contacts():
    with Pool(2) as pool:
        for level in (0, 1):
            row = pentagon.trial(os.environ["OPH_REPLAY_KERNEL"], pool, level, count=6)
            assert row["count"] == 6


def test_all_column_bounds():
    # Optimize the predecessor masses independently for a single target
    # column. The two rows enforce the separate rational sign equations.
    from scipy.optimize import linprog

    constraints = [[1, 1, 1, 0, 0, 0], [0, 0, 0, 1, 1, 1],
                   [3, 1, -3, -1, -3, 3], [7, -3, -3, -3, 7, -3]]
    # h+ - h- + k+ + k- = 0 and h+ + h- + 5(k+ - k-) = 10.
    for i, unit in enumerate(np.eye(6)):
        lo = linprog(unit, A_eq=constraints, b_eq=[1, 1, 0, 10])
        hi = linprog(-unit, A_eq=constraints, b_eq=[1, 1, 0, 10])
        assert lo.success and hi.success
        assert abs(lo.fun-(.7 if i in (0, 4) else 0)) < 1e-10
        assert abs(-hi.fun-(.9 if i in (0, 4) else .3 if i in (1, 3) else .2)) < 1e-10


def test_pair_cut():
    from itertools import combinations

    pairs = list(combinations(range(5), 2))
    for pair in pairs:
        assert any(set(pair) in ({j, (j-1) % 5}, {(j-2) % 5, (j-4) % 5})
                   for j in range(5))


def test_recorded_comparisons():
    rows = pentagon.records()
    assert len(rows) == 2
    for level, row in enumerate(rows):
        assert row["first"] == 53400000+level*100000
        assert row["count"] == (2048, 4096)[level]
        assert len(row["digests"]) == len(set(row["digests"])) == 2
        assert all(len(bytes.fromhex(d)) == 32 for d in row["digests"])
        assert len(row["changed"]) == 20*4**level
        assert all(x == y for x, y in row["changed"])
        assert sum(x for x, _ in row["changed"]) == (7482, 60529)[level]
        assert row["totals"][0][4] == 0
        assert row["totals"][1][4] == (7482, 60529)[level]
        assert row["totals"][0][3] == row["totals"][1][3]
        if level:
            assert (row["changed"][0][0], row["changed"][12][0]) == (742, 714)
        main, control = pentagon.estimates(row)
        for scores in (main, control):
            assert all(abs(mean-predicted) < half for mean, half, predicted in scores)
        assert main[0][0]-main[0][1] > control[0][0]+control[0][1]
        assert main[-1][0] > main[-1][1] and control[-1][0] < -control[-1][1]
