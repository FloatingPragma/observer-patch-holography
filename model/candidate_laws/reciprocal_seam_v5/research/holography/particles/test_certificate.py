"""Certify the centre effects using interval arithmetic on the ordered v5 tree."""

from itertools import permutations

from flint import acb_mat, arb, arb_mat, ctx
import numpy as np

from . import exchange as ex, forecast, motion, pulse


def _frame(q, stops, shifted=False):
    # Act on each launch column directly, without a numerical logarithm or
    # inference from observed words. A crossing pays one squared contrast.
    words = list(permutations(range(4)))
    gates = []
    for j in (1, 2, 3):
        h = acb_mat(24, 24)
        for k, w in enumerate(words):
            moved = list(w)
            moved[0], moved[j] = moved[j], moved[0]
            h[k, k] = arb.pi()/4 + (arb(int(shifted))/1000 if w[0] == 0 else arb(q*q)/108)
            h[k, words.index(tuple(moved))] -= arb.pi()/4
        gates.append((h*(-1j)).exp())
    step = gates[2]*gates[1]*gates[0]
    op = acb_mat(24, 6)
    for k in range(6):
        op[k, k] = 1
    rows = {}
    for t in range(1, max(stops)+1):
        op = step*op
        if t not in stops:
            continue
        for site in range(4 if t in motion.SITES else 1):
            ii = [k for k, w in enumerate(words) if w[site] == 0]
            z = [sum(op[k, j].conjugate()*op[k, 0] for k in ii) for j in range(6)]
            row = [z[i].real for i in (0, 1, 2, 5)] + [2*z[3].real, -2*z[3].imag]
            if site == 0:
                rows[t] = row
            else:
                expected = ex.reader(q, motion.SITES, site)[motion.SITES.index(t)]
                assert all(abs(a-float(b)) < arb("1e-10") for a, b in zip(row, expected, strict=True))
    ref = ex.reader(q, stops, offset=.001 if shifted else 0.)
    exact = arb_mat([rows[t] for t in stops])
    assert all(abs(d) < arb("1e-10") for d in (exact-arb_mat(ref.tolist())).entries())
    return rows


def _span(rows):
    a = arb_mat([row[1:] for row in rows])
    assert (a.transpose()*a).det() > 0


def _range(row, single=False):
    # The two scalar representations and the two-dimensional representation.
    a, t, u, v, c, d = row
    plus = a+t+u+v+c
    if single:
        return [plus]
    minus = a-t-u-v+c
    radius = ((t-(u+v)/2)**2 + 3*((u-v)**2+d*d)/4).sqrt()
    return [plus, minus, a-c/2-radius, a-c/2+radius]


def _separation(q, rows):
    x = [-a+2*b-3*c for a, b, c in zip(*[rows[t] for t in ex.TEST], strict=True)]
    y = _range(rows[29], single=q == 3)
    if q == 1:
        assert min(_range(x)) > arb(".490")
        assert max(y) < arb(".167")
    elif q == 4:
        assert max(_range(x)) < arb(".477")
        assert max(y) < arb(".412")
    else:
        assert min(y) > arb(".632")


def _alternative(rows, shifted):
    # At contrast four, reproduce the three unperturbed rates of three
    # distinct sharp colours with ZERO alternating weight.
    s = arb(4)/15
    a = arb_mat([rows[t] for t in ex.TEST])
    v = arb_mat([[1], [s], [s], [s], [(3*s-1)/2], [0]])
    basis = arb_mat([[0, 0, 0], [1, 0, 0], [-.5, arb(3).sqrt()/2, 0],
                     [-.5, -arb(3).sqrt()/2, 0], [0, 0, 0], [0, 0, arb(3).sqrt()/2]])
    distinct = arb_mat([[1], [0], [0], [0], [0], [0]])
    r = (a*basis).solve(a*(distinct-v))
    assert sum(t*t for t in r.entries()) < (1-s)**2
    diff = arb_mat([shifted[29]])*(v+basis*r-distinct)
    assert diff[0, 0] > arb(".0017")


def test_full_frame_and_separating_readings():
    with ctx.workprec(448):
        for q in pulse.CONTRASTS:
            rows = _frame(q, ex.STOPS+ex.TEST+motion.SITES+motion.LATE)
            shifted = _frame(q, ex.TEST, True)
            for stops in (ex.STOPS[:5], ex.STOPS, forecast.POOLED):
                _span([rows[t] for t in stops])
            _span([rows[t] for t in ex.TEST]+[shifted[11], shifted[29]])
            _separation(q, rows)
            if q == 4:
                _alternative(rows, shifted)
