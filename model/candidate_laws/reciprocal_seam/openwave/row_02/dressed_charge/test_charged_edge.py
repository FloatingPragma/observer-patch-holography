"""Exact source checks, root counts, charging meter and scale controls."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    charged_edge as edge, edge_clock as clock, frame_reference,
)


def test_all_strict_writes_signed_cuts_and_parked_words():
    for m in range(1, 17):
        path, _, edges = edge.layout(m)
        w, f = edge.prepare(m)
        stock, _ = edge.plan(m)
        assert set(edge.shutters(m)).isdisjoint(tuple(sorted(e)) for e in edges)
        assert sum(stock[i] == 6 for i in stock) == 1
        assert [f[i, j] for i, j in zip(path, path[1:])] == (
            [-3, 2, -3]+[-2, 0, -1, -3]*(m-1)+[0])
        assert (f[2661, 2682], f[2682, 2685]) == (0, -3)
        assert edge.costs(m) == tuple([0, -3, 4, 1]+[0, 3, 4, 1]*(m-1)+[4])
        parked = dict(w)
        parked[2661], parked[2685] = 0, edge.L
        prior = edge.source.cuts(edges, stock, parked)
        assert sum(a*a for a in prior.values()) == sum(a*a for a in f.values())
        assert (prior[2661, 2682], prior[2682, 2685]) == (3, 0)
        # Reconstruct each sharp location from zero using only divergence.
        for j, t in zip(path, edge.costs(m), strict=True):
            copy = w.copy()
            copy[path[0]], copy[j] = copy[j], copy[path[0]]
            flux = edge.source.cuts(edges, stock, copy)
            assert sum(a*a for a in flux.values())-sum(a*a for a in f.values()) == 3*t
    for m in (0, 17):
        with pytest.raises(ValueError):
            edge.layout(m)


def test_projection_and_inverse_trace_by_independent_integer_roots():
    for m in range(1, 17):
        d = edge.jacobi(m).diagonal().tolist()
        lo, hi = edge.certificate(m)
        assert 0 < lo < hi < F(1, 1000)
        for t, count in ((lo, 0), (hi, 1), (F(1, 36), 1)):
            assert clock.below(d, 36*t.numerator, t.denominator) == count
        # The link form vanishes on this trial. Only its last entry costs work.
        y = [F(1)]
        for t in (6, 3, 4, 4)+(3, 3, 4, 4)*(m-1):
            y.append(y[-1]*t/6)
        assert y[-1] == F(2, 9**m)
        v = list(edge.jacobi(m).astype(object)@np.array(y, dtype=object))
        assert v[:-1] == [0]*(4*m) and v[-1] == y[-1]
        assert lo < y[-1]**2/(36*sum(x*x for x in y))
        clock.controls(m)


def test_counts_all_lengths_and_held_comparisons():
    for m in range(1, 17):
        session = clock.simulate(m)
        inferred = session["phase"]
        # Integer brackets are much narrower than a double at the longest sizes.
        d = edge.jacobi(m).diagonal().tolist()
        a, b = [F(float(z)) for z in inferred]
        assert a > 0
        assert clock.below(d, 36*a.numerator, a.denominator) == 0
        assert clock.below(d, 36*b.numerator, b.denominator) == 1
        target = frame_reference.ELECTRON/frame_reference.PLANCK
        assert (a > target if m <= 10 else b < target)
        assert session["delay"] == 2**(len(session["positive"])-2)
    assert clock.simulate(11)["delay"] == 2**75
    assert clock.simulate(16)["delay"] == 2**107


def test_independent_delay_average_and_rejected_counts():
    for m in (1, 11, 16):
        matrix = edge.jacobi(m)
        vals, vectors = eigh_tridiagonal(matrix.diagonal()/36, matrix.diagonal(1)/36)
        waits = np.arange(clock.WIDTH)
        mean = np.exp(-1j*np.outer(waits, vals)).mean(axis=0)
        for i in (0, 1, 12):
            delay = 0 if i == 0 else 1 << (i-1)
            independent = np.sum(vectors[0]**2*mean**2*np.exp(-1j*delay*vals))
            assert clock.spectrum(m)[i] == pytest.approx(independent, abs=1e-10)
    data = np.array(clock.simulate(11)["positive"])
    with pytest.raises(ValueError, match="Horizon"):
        clock.infer(data[:-2])
    with pytest.raises(ValueError, match="Incomplete"):
        clock.infer(data.astype(float))
    data[-1] = clock.SHOTS//2
    with pytest.raises(ValueError, match="visibility"):
        clock.infer(data)
