"""Intertwine whole-exchange dynamics, pulses and reservoir moves on every column."""

import numpy as np
import pytest
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import expm_multiply

from ...openwave.calibration import locality
from . import compare, meter, reservoir
from .arms import Arms
from .channels import Tracks, product_contact


def small(matrix):
    assert np.max(abs(matrix.data), initial=0.) < 1e-12


def test_single_track_is_the_native_contact():
    for neutral in (False, True):
        s, _ = locality.sector(neutral)
        for links in s.layers:
            np.testing.assert_allclose(product_contact([s], links), s._generator(links),
                                       rtol=0, atol=1e-14)


@pytest.mark.parametrize("n", (3, 5))
def test_whole_track_intertwining(n):
    tracks = Tracks(n)
    assert len(tracks.ids) == (120 if n == 3 else 30240)
    s = Arms(n)
    code = tracks.encode(s.lookup, True)
    even = tracks.encode(s.lookup, False)
    small(code.T @ code - eye(len(s.words)))
    small(even.T @ even - eye(len(s.words)))
    small(even.T @ code)
    small(tracks.h @ code - code @ coo_matrix(s.h))
    small(tracks.h @ even - even @ coo_matrix(Arms(n, graded=False).h))
    # Every signed channel assignment gives the same sorted slot readings.
    labels = code.indices
    np.testing.assert_array_equal(np.sort(tracks.field, axis=1).transpose(0, 2, 1),
                                  np.sort(s.links[labels], axis=2))
    for j in range(2*n-1):
        left, right, both = s.pairs[j]
        one = coo_matrix((np.ones(len(left)), (right, left)), shape=s.h.shape)
        small(tracks.shift(j) @ code - code @ one)
        # Replacing the order sign by a recorded sharp order changes a swap.
        column = code[:, both[0]]
        odd = tracks.swap(j) @ column
        small(odd + column)
        assert not np.any(tracks.swap(j).diagonal()[column.nonzero()[0]])
    for fixed in (False, True):
        out, start = reservoir.moves(s, fixed)
        move = coo_matrix((np.ones(len(out)), (out, start)), shape=s.h.shape)
        lifted = (tracks.shift(n) @ tracks.shift(n-2) if fixed
                  else tracks.shift(n-1).T)
        small(lifted @ code - code @ move)


def test_recording_the_order_changes_the_price():
    tracks = Tracks(5)
    s = Arms()
    v = compare.fill(s, meter.angles(meter.infer(compare.moving(s))))
    odd = tracks.encode(s.lookup, True)
    even = tracks.encode(s.lookup, False)
    ordered = np.flatnonzero(np.all(np.diff(tracks.sites, axis=1) > 0, axis=1))
    # Condition on one copied order. Relabelling gives the other 119 cases.
    sharp = np.zeros(len(tracks.ids), complex)
    sharp[ordered] = v[odd.indices[ordered]]
    for psi, expected in ((odd @ v, 4.58987665), (even @ v, 2.96362927),
                          (sharp, 3.77675296)):
        loads = np.bincount(odd.indices, weights=abs(psi)**2)
        np.testing.assert_allclose(loads, abs(v)**2, rtol=0, atol=1e-12)
        assert abs(np.vdot(psi, tracks.h @ psi) - expected) < 1e-8
    after = expm_multiply(-3j*tracks.h, sharp)
    assert .0023436 < abs(np.vdot(sharp, after))**2 < .0023438
    assert Arms(graded=False).cost[0] < 2.222
