"""Compare both wirings with the booked v4 releases on their full input spaces."""

from itertools import product

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import eye, kron

from ... import cell
from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ..internal_charge.contacts import MOVING, REST, SITES, port
from . import matching
from .release import Release
from .source import OPENINGS, Source, prices


@pytest.mark.parametrize("fork", (False, True))
def test_four_collars_close_and_discriminate(fork):
    for lead, opening in enumerate(OPENINGS):
        a = Source(lead=lead, opening=opening, fork=fork)
        assert 4*opening.amplitude**2 == 1
        records, stores = a.survey()
        assert np.all(records == records[0])
        assert np.all(records[:, :, 0] == -3)
        assert np.array_equal(records[0, :, 1], [-3, -3, 0, 0])
        assert np.array_equal(records[0, :, 2], [-3, 0, -3, 0] if fork else [0]*4)
        assert np.array_equal(stores, 9*(np.array([8, 7])+lead+int(fork)))
        assert np.array_equal(records[0, :, 3], stores.repeat(2))
        assert sum(d for _, _, d in a.tree.journal) == 0
    for stock, bias in product(cell.LABELS, (-2, 0, 1, 2)):
        fields, stores, q = prices(stock=stock, bias=bias, fork=fork)
        assert fields == stores and q == cell.Q[stock-1]
        assert abs((fields[0]-fields[1])*PHASE_DENOMINATOR-q*(2*bias+q)) < 1e-12


def test_two_live_contacts_and_the_native_fork_control():
    s = Sector([(0, 1), (2, 3), (1, 2)], {0: 5, 1: 0, 2: 4, 3: 0}, [-3, 0, 0])
    ids = [s.words.index(x+y) for x in [(5, 0), (0, 5)] for y in [(4, 0), (0, 4)]]
    v = kron(np.eye(len(s.words))[:, ids], eye(2*SITES))
    guide = Release()
    diff = matching.layer(s, s.layers[0]) @ v-v @ guide.h+guide.fields[1]*v
    assert np.linalg.norm(diff.data) < 1e-12
    single = Release(fork=True)
    assert np.linalg.norm((single.h-guide.h-eye(8*SITES)/12).data) < 1e-12
    # The fork needs an endpoint exchange across the inlet.
    f = Sector([(1, 3), (2, 4), (0, 1), (0, 2)],
               {i: 5 if i == 3 else 0 for i in range(5)}, [3, 0, 3, 0])
    assert sum(p for a, p in f.distribution(1).items() if a[2]+a[4]) == 0
    assert f.distribution(3)[(5, 0, 0, 0, 0)] > .124
    v = np.kron(np.eye(4), port(REST)[:2*SITES, :2])
    h = v.conj().T @ (single.h @ v)
    assert np.linalg.norm(single.h @ v-v @ h) < 1e-12
    h = h[::2, ::2]
    assert abs(sum(abs(expm(-1j*h)[1::2, 0])**2)-.5) < 1e-13


def test_native_column_phases_and_a_moving_exception():
    mixed = Sector([(0, 1), (2, 3), (2, 1)], {0: 5, 1: 1, 2: 4, 3: 0}, [-1, 2, 1])
    path = Sector([(0, 16), (16, 12)], {0: 5, 16: 1, 12: 1}, [-2, -1])
    for s in (mixed, path):
        for n in (1, 4):
            native = np.column_stack([s.evolve(n, v) for v in np.eye(len(s.words))])
            target = matching.embed(s) @ np.kron(native, np.eye(2))
            assert np.linalg.norm(matching.propagate(s, n)-target) < 1e-10
    for q, expected in ((REST, .82966497), (MOVING[0], .55644198)):
        y = matching.propagate(path, 4, q)[:, 0].reshape(len(path.words), -1)
        assert abs(np.linalg.norm(y[path.words.index((1, 5, 1))])**2-expected) < 1e-8


def test_complete_five_level_output_including_hold():
    for n in (1, 2, 7):
        branches = []
        for i in cell.LABELS:
            s = Sector([(0, 1)], {0: i, 1: 0}, [0])
            _, fields = cell.reference(i)
            f = np.exp(-1j*n*np.dot(fields, fields)/PHASE_DENOMINATOR)
            v = matching.embed(s)
            y = f*matching.propagate(s, n)[:, :2]
            assert np.linalg.norm(y-v @ (v.conj().T @ y)) < 1e-11
            branches.append((v.conj().T @ y).reshape(2, 2, 2))
        expected = cell.route(n)[:, :, None, None]*np.eye(2)
        assert np.linalg.norm(np.stack(branches, axis=1)-expected) < 1e-11
