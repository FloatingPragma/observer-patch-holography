"""Check both outcomes by a direct, conditioned calculation in position space."""

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ..turning_scale import frame as f
from . import handoff, portal


def physical(bank, address, h, line):
    contact = np.zeros((257, 257), complex)
    j = 4*np.ravel_multi_index(address, (4, 4, 4))
    contact[j:j+4, 256] = -2*f.G*f.port(bank, line)/handoff.DIVISOR
    free = block_diag(h, (-1)**bank*f.G)
    return expm(-8192j*(free+contact+contact.conj().T))


@pytest.mark.parametrize("bank,line", [(0, 0), (1, 1)])
def test_collapsed_guide_on_both_branches(bank, line):
    w = portal.background()
    reports, meters = handoff.transfer(w, bank, line, line, 7)
    columns = np.column_stack([f.columns(k) for k in f.GRID])
    filled = columns @ w @ columns.conj().T
    h = f.G*sum((a+a.conj().T)/2 for a in f.physical())
    left = physical(bank, (0, 0, 0), h, line)
    right = physical(bank, (1, 2, 3), h, line) @ block_diag(expm(-7j*h), 1.)
    out = left @ block_diag(filled, 1-bank) @ left.conj().T
    s = (-1)**bank
    p = s*(1-bank-out[-1, -1].real)
    cross = np.outer(out[:-1, -1], out[-1, :-1])
    readings = []
    work = []
    for weight, sign in ((p, s), (1-p, -s)):
        active = out[:-1, :-1]+sign*cross/weight
        work.append(np.trace((active-filled) @ h).real)
        end = right @ block_diag(active, bank) @ right.conj().T
        r = s*(end[-1, -1].real-bank)
        readings.extend([weight*r, weight*(1-r)])
    assert np.allclose(reports, readings, atol=1e-10, rtol=0)
    x, y = meters[0]
    total = p*f.G+4*f.G*(y-x)[0, 1].real/handoff.DIVISOR
    assert abs(p*work[0]+(1-p)*work[1]-total) < 1e-8
    assert abs(total-work[0]) <= (1-p)*7*f.G
    assert abs(work[0]-.392701) < 1e-6
    assert work[1] > 0


def test_bad_clock_and_unequal_idle_prices():
    w = portal.background()
    for options, ceiling in ((dict(matched=False), .00051), (dict(spacing=2), .00005)):
        h, k, _ = handoff.generator(0, 0, handoff.LEFT, **options)
        u = expm(-8192j*(h+k))
        out = u @ block_diag(w, 1.) @ u.conj().T
        assert 0 < 1-out[-1, -1].real < ceiling
