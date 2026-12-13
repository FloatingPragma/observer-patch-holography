"""Audit the matched swap and a second propagation from the two phase flags."""

from math import sqrt

import numpy as np
from scipy.sparse import diags, eye
from scipy.special import jv

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_whole as w

f = w.f


def test_matched_opposite_endpoints_and_the_energy_distribution():
    assert any(np.array_equal(w.ROTATION, p) for p in f.w.ob.marker.geometry()[1][::2])
    edges = f.p.CENTRE+f.EXTRA+f.p.BRIDGES
    assert {frozenset(w.SITES[[i, j]]) for i, j in edges} == set(map(frozenset, edges))
    assert np.array_equal(w.MIRROR[w.MIRROR], np.arange(len(w.MIRROR)))
    assert np.array_equal(f.SINGLES[w.MIRROR], 3-f.SINGLES)
    assert np.array_equal(f.LOWERS[w.MIRROR], 2-f.LOWERS)
    for n in range(3):
        _, arms = w.launch(n)
        assert np.allclose(arms.T@arms, np.eye(2))
        h = f.generator()
        if n:
            h = h+diags(w.live.electric(n))
        assert (h[w.MIRROR, :][:, w.MIRROR]-h).nnz == 0
        block = arms.T@(h@arms)
        np.testing.assert_allclose(block, np.eye(2)*block[0, 0], atol=1e-13)
        assert np.linalg.norm(h@arms-arms@block) > .5
    # Deliberately omit the rotation in the second chamber.
    pair = np.column_stack([f.lift(i, f.source()[1]) for i in [0, 1]])
    assert abs(np.diff(np.diag(pair.T@(f.generator()@pair)))[0]) > .06


def test_power_certificate_and_second_reduction():
    t, raw, split = w.basis()
    q, norm = w.service(t, raw, split)
    np.testing.assert_allclose(t@np.array(q, float).ravel()/sqrt(float(norm)),
                               f.source()[1], atol=1e-13)
    cert = w.certificate()
    assert [row["rank"] for row in cert.values()] == [2, 1, 2]
    np.testing.assert_allclose([row["coefficient"] for row in cert.values()],
                               [7.409431097, 6.017294186, 7.597121217], atol=1e-9, rtol=0)
    for n, cross in enumerate(([482, 91, 592], [968, 906, 236], [723, 767, 858])):
        result = w.modular(n)
        assert result["norm"] == 607 and result["roots"] == [244, 162]
        assert result["cross"] == cross


def evolve(h, v):
    """Simultaneously replay the two terminal phases by Chebyshev expansion."""
    dates = np.array(w.TIMES)*11
    order = np.arange(460)
    weights = 2*(-1j)**(order[:, None] % 4)*jv(order[:, None], dates)
    g = h/11-eye(h.shape[0])
    x, y = v, g@v
    result = np.stack([x*a/2+b*y for a, b in zip(*weights[:2], strict=True)])
    for q in weights[2:]:
        x, y = y, 2*(g@y)-x
        result += q[:, None, None]*y
    return np.exp(-1j*dates)[:, None, None]*result


def test_independent_phase_launch():
    for n in range(3):
        _, arms = w.launch(n)
        flags = arms@np.array([[1., 1.], [1j, -1j]])/sqrt(2)
        h = f.generator()
        if n:
            h = h+diags(w.live.electric(n))
        assert np.max(abs(h).sum(axis=1)) < 22
        data = w.experiment(n)["contrasts"]
        for t, states in zip(w.TIMES, evolve(h, flags), strict=True):
            def contrast(y):
                currents = (states.conj()*(1j*(h@(y[:, None]*states)
                                                -y[:, None]*(h@states)))).sum(axis=0).real
                return (currents[0]-currents[1])/2

            charge = (f.NEGATIVE, f.SINGLES-f.LOWERS, f.LOWERS)[n]
            hits = np.linalg.norm(f.star.basis().T@states[w.live.DST], axis=0)**2
            measured = [contrast(f.CENTRE), contrast(charge), (hits[0]-hits[1])/2]
            # B's line projector is invariant under the matched recharting.
            for control, row in data[t].items():
                expected = measured if control == "coherent" else [0]*3
                for x, band in zip(expected, [*row["velocity"], row["line"]], strict=True):
                    assert band[0] <= x <= band[1]
    # At delay 12 the movement of the partner's charge opposes its material response.
    r = w.experiment(1)['contrasts'][12]['coherent']
    assert r['velocity'][0][1] < 0 < r['velocity'][1][0]
