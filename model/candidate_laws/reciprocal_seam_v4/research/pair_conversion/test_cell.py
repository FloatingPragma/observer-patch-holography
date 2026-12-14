"""One-cell transfer, including every held phase of the registered five-input test."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from ... import cell
from . import contact, path


def test_entire_reference_columns():
    for t in (1, 2):
        baseline = cell.route(t)
        neutral = expm(-1j*t*contact.side()) @ contact.EMPTY
        for label in cell.LABELS:
            tail, costs = cell.reference(label)
            held = tuple((j, 0) for j in reversed(tail))
            occupied = (label, 0)
            start = held + (occupied, path.BLANK)
            assert path.fluxes(start, (0,)*5)[1] == tuple(-v for v in reversed(costs)) + (0,)
            words, h = path.sector([start], (0,)*5, (4, 5))
            assert len(words) == 22
            launched = np.zeros(22)
            launched[0] = 1
            received = expm_multiply(-1j*t*h, launched)
            # Match full amplitudes with the same leaf dressing at either end.
            # Equality covers coherent superpositions and the missed arrivals.
            for j, k in enumerate(contact.BASIS):
                empty = (k, -k)
                for end, pair in enumerate(((occupied, empty), (empty, occupied))):
                    amplitude = received[words.index(held + pair)]
                    assert abs(amplitude - neutral[j]*baseline[end, label-1]) < 1e-12
        if t == 2:
            # A bare vacancy question would fail on a dressed blank.
            assert abs(neutral[0])**2 < .001


def test_omitting_leaf_transport_loses_arrivals():
    baseline = cell.route(2)
    for label in cell.LABELS:
        tail, _ = cell.reference(label)
        held = tuple((j, 0) for j in reversed(tail))
        start = held + ((label, 0), path.BLANK)
        words, h = path.sector([start], (0,)*5, (4, 5), carry=False)
        assert not (h - h.T).nnz
        launch = np.zeros(len(words))
        launch[0] = 1
        v = expm_multiply(-2j*h, launch)
        accepted = [w[-1] == (label, 0) and sum(w[-2]) == 0 for w in words]
        assert .3219 < np.linalg.norm(v[accepted])**2 < .3227
        assert abs(baseline[1, label-1])**2 > .997
