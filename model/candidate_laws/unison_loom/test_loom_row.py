"""A detector control that removes only the central unit impulse."""
import json

import numpy as np
from scipy.linalg import null_space

from ..unison_weave.gate import seats
from . import row
from .balance import observations


def test_basis_and_flip():
    assert np.linalg.matrix_rank(row.CONTRAST)==3
    np.testing.assert_allclose(row.CONTRAST@np.ones(4),0)
    np.testing.assert_allclose(row.CONTRAST@[1,1,0,0],row.TARGET)
    np.testing.assert_allclose(row.CONTRAST@[2,0,0,0],[2,0,1])
    v = null_space(np.array([[1,1,1,1],[1,-1,0,0]]))
    np.testing.assert_allclose(np.array([1,-1,0,0])@v,0,atol=1e-14)


def test_actual_controls():
    data = []
    for l,s in row.BOOKINGS:
        if l!=2:
            continue
        info,tape,signs,_ = row.receive(row.HERE/'records'/f'L{l}-{s}')
        trial = row.read(info,tape)
        np.testing.assert_array_equal(trial[0],seats(info)[1].sum(axis=0))
        flux = observations(info,tape,signs)[2]
        changed = row.read(info,dict(tape,close=tape['close']-flux))
        np.testing.assert_allclose(trial[1]-changed[1],
                                   trial[0]*np.array([1,1,0,0])-trial[2],atol=1e-10)
        np.testing.assert_array_equal(trial[3],changed[3])
        data.append(trial)
    out = row.pool(data)
    assert np.linalg.eigvalsh(out['covariance']).min()>0
    saved = json.loads((row.HERE/'row.json').read_text())['2']['total']
    np.testing.assert_allclose(out['contrast_bits'], saved['contrast_bits'])
    np.testing.assert_allclose(out['covariance'], saved['covariance'])
