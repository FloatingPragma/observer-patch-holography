"""Cross-check the charge readout using an independently assembled Hamiltonian."""
from fractions import Fraction as F
from itertools import product

import numpy as np
import pytest
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import open_recoil as o


def test_reciprocal_booking_and_fields():
    sites, edges, start, charges = o.layout()
    incidence = np.zeros((13, 15), dtype=int)
    for i, (x, y) in enumerate(edges):
        incidence[x, i], incidence[y, i] = 1, -1
    assert np.array_equal(incidence @ start, 28*np.array(charges))
    for parked, parity in product((False, True), (0, 1, -1)):
        a, b = o.prepare(o.L, o.U, o.D, parity, parked=parked)
        for bank in (a, b):
            assert len({k[1] for k in bank}) == 1
            for w, f in bank:
                assert sorted(w) == [0]*4+[3]*6+[4, 5, 6]
                assert w[sites.index(o.X)] == 3
                assert w[sites.index(o.C if parked else o.Y)] == 0
                rho = np.array([o.CHARGE_THIRDS[v] for v in w])
                assert np.array_equal(incidence @ (np.array(start)+28*np.array(f)), 28*rho)
                assert o.route((w, f), o.A, o.B, o.A) == (w, f)
                assert sum(f[i]**2 for i in range(15)) == 9*((bank is b)+2*(not parked))
    with pytest.raises(ValueError):
        o.prepare(o.L, o.U, o.L, -1)
    with pytest.raises(ValueError):
        o.step({}, F(1, 3))


def corners(a, b, gain):
    """Build the Hermitian compression through three exchanges in absolute units."""
    sites, edges, base, _ = o.layout()
    charge = (0, 1, 1, 1, 0, -3, -3)
    keys = list(a)+list(b)
    number = {k: i for i, k in enumerate(keys)}
    links = []
    end = 0
    for _ in range(3):
        begin, end = end, len(keys)
        for i in range(begin, end):
            w, f = keys[i]
            for j, (x, y) in enumerate(edges):
                if w[x] == w[y]:
                    continue
                v, d = list(w), list(f)
                v[x], v[y] = w[y], w[x]
                d[j] += charge[w[y]]-charge[w[x]]
                k = tuple(v), tuple(d)
                if k not in number:
                    number[k] = len(keys)
                    keys.append(k)
                if i < number[k]:
                    links.extend([(i, number[k], -gain/2), (number[k], i, -gain/2)])
    for i, (w, f) in enumerate(keys):
        price = sum((x/28+d)**2 for x, d in zip(base, f, strict=True))/36
        links.append((i, i, price+gain/2*sum(w[x] != w[y] for x, y in edges)))
    u, v, entries = zip(*links)
    mat = coo_matrix((entries, (u, v)), shape=(len(keys),)*2).tocsr()
    mask = [i for i, (w, _) in enumerate(keys) if charge[w[sites.index(o.B)]] == -3]
    amps = np.array([[a.get(k, 0)+z*b.get(k, 0) for z in (1, -1, 1j, -1j)]
                     for k in keys])/np.sqrt(2*len(a))
    return mat, mask, amps


@pytest.mark.parametrize("r", [-1, 0, 1])
def test_direct_clock_and_charge(r):
    a, b = o.prepare(o.L, o.U, o.D, r)
    mat, mask, psi = corners(a, b, 1)
    rhs = mat @ psi
    energy = (psi.conj()*rhs).sum(axis=0).real
    assert np.allclose(energy-energy[0], [0, 1, .5, .5], atol=1e-13, rtol=0)
    first = 2*np.sum(psi[mask].conj()*rhs[mask], axis=0).imag
    second = 2*np.sum(abs(rhs[mask])**2-psi[mask].conj()*(mat@rhs)[mask], axis=0).real
    rates, err, even, odd = o.trial(o.L, o.U, o.D, r)
    assert abs(first[2]-first[3]-float(odd)) < 1e-13
    assert abs(second[0]-second[1]-float(even)) < 1e-13
    evolved = expm_multiply(-1j*float(o.TIME)*mat, psi)
    prob = np.sum(abs(evolved[mask])**2, axis=0)
    assert max(abs(prob-np.array(list(map(float, rates.values()))))) < float(err)


def test_ties_and_changed_spectators():
    for q, h, c, r in ((5, 4, 5, 0), (6, 4, 6, 0), (5, 4, 6, 1)):
        rates, _, even, _ = o.trial(q, h, c, r)
        assert even == F(11, 28)
        if q == c == o.L:
            reference = rates
        assert rates == reference
    for h in (o.U, o.V):
        for r in (-1, 0, 1):
            # The far colour assignments alter higher orders but leave
            # the two local derivatives unchanged.
            assert o.trial(5, h, 6, r, varied=True)[2:] == (F(-3, 28)+F((h == 0)+r, 2), 1)
    early = o.trial(o.L, o.U, o.L, parked=True)
    late = o.trial(o.D, o.V, o.L, parked=True)
    assert early[2:] == (F(-17, 28), 1)
    assert late[2:] == (F(-3, 28), 1)
    assert o.trial(o.L, o.V, o.L, parked=True)[2:] == late[2:]


def test_simultaneous_receiver_intervals():
    bank = o.survey()
    assert len(bank) == 48
    for (g, h, q, c, r, parked), row in bank.items():
        assert all(0 < k < o.SHOTS for k in row["counts"])
        lo, hi = row["inertia"]
        assert lo < 2/g < hi and hi-lo < .02
        assert abs(row["odd"]-g) < row["odd_error"]
        if not parked:
            lo, hi = row["visibility"]
            s = r or int(q == c)
            assert s-.23 < lo < s < hi < s+.23
