"""An electric comparison of the two arms, with the direct transfer separated."""
from itertools import product

import numpy as np

from ...unison_loom import balance
from .. import charge_survey as survey

PANELS = list(product((0, 1), ('all', 'quiet'), (0, -1, 1)))
KINDS = survey.KINDS
NAMES = [k for k in KINDS]+['loop_'+k for k in KINDS]+['cross']
PRICES = 2.**np.arange(-4, 7)


def fuse(info, tape, mask, n):
    """Minimum variance impulse on each contact. Use no sign outcomes."""
    d, _, flux, _, _, _, opening, closing, z, b = balance.observations(info, tape, mask)
    current = flux[:n]
    x = current-z[:n]@b.T
    y = (closing-opening)[:n]
    m, v = survey.combine(dict(X=x, Y=y, U=3*balance.ALPHA*b@b.T))
    if np.linalg.eigvalsh(v)[-1] > 2.:
        raise ArithmeticError('different electric covariance')
    return m, v, current, np.nonzero(d)[1].reshape(len(d), 3)


def panels(trips, flux, edges):
    """One plus and one minus at each separate opening of a trip."""
    w = np.zeros((len(PANELS), len(flux), len(edges)), dtype=int)
    busy = (flux[:, edges] != 0).any(axis=2)
    for charge, start, end, home, away in trips:
        for i, (lag, subset, sign) in enumerate(PANELS):
            if sign and sign != charge:
                continue
            t = np.arange(start, end)-lag
            a = np.asarray(away)
            if subset == 'quiet':
                use = ~busy[t, home] & ~busy[t, a]
                t, a = t[use], a[use]
            w[i, t, home] += 1
            w[i, t, a] -= 1
    if np.max(abs(w)) > 1 or w.sum(axis=2).any():
        raise ValueError('reused or unmatched exposure')
    # A quiet report leaves the travelling mark at the same address.
    # At the two ends of the interval the mark must move.
    for sign in (0, -1, 1):
        i, k = (PANELS.index((lag, 'quiet', sign)) for lag in (0, 1))
        if not np.array_equal(w[i], w[k]):
            raise ValueError('a charge moved without an electric transfer')
    return w


def estimate(trips, m, v, flux, edges):
    """Carry the covariance between triples on common contacts through every contrast."""
    w = panels(trips, flux, edges)
    t, site = np.nonzero(w.any(axis=0))
    coeff = w[:, t, site]
    e = edges[site]
    z = m[t[:, None], e]
    j = flux[t[:, None], e]
    blocks = v[e[:, :, None], e[:, None, :]]
    if np.linalg.eigvalsh(blocks).max(initial=0.) > .55:
        raise ArithmeticError('different local covariance')

    def gather(local):
        a = np.zeros((len(PANELS), *m.shape))
        for h, row in enumerate(local):
            np.add.at(a[h], (t[:, None], e), row)
        return a

    copies = gather(abs(coeff[:, :, None])).max(axis=(1, 2))
    transfer, totals, gradients = [], [], []
    for name in NAMES:
        kind = name.removeprefix('loop_')
        if name == 'cross':
            slope = -j/9
            values = ((z-j)*slope).sum(axis=1)
        else:
            if name in KINDS:
                # Subtract the common zero-impulse value before summing.
                power = (j*j).sum(axis=1)
                ref = -power/18 if kind == 'curvature' else sum(
                    weight*np.expm1(-a*power) for weight, a in survey.factors(kind))
                transfer.append(coeff@ref)
            if not len(t):
                values, slope = np.zeros(0), z
            else:
                values, slope = survey.local(z if name == kind else z-j, blocks, kind)
        totals.append(coeff@values)
        grad = gather(coeff[:, :, None]*slope)
        gradients.append(((grad@v)*grad).sum(axis=(1, 2)))
    totals = np.array(totals)
    np.testing.assert_allclose(totals[0], transfer[0]+totals[3]+totals[6], atol=1.e-10, rtol=0.)
    return dict(count=abs(coeff).sum(axis=1)//2, copies=copies, total=totals,
                transfer=np.array(transfer), gradient=np.array(gradients))


def hessian(kind):
    if kind == 'cross':
        return 0.
    if kind == 'curvature':
        return 1/9
    return sum(weight*2*a/(1-4*a)**2.5 for weight, a in survey.factors(kind))


def summary(rows):
    counts, totals, transfer, gradients = [sum(r[k] for r in rows)
                                          for k in ('count', 'total', 'transfer', 'gradient')]
    copies = np.max([r['copies'] for r in rows], axis=0)
    tail = np.log(2*len(PRICES)*len(PANELS)*len(NAMES)/.001)
    result = {}
    for i, (lag, subset, charge) in enumerate(PANELS):
        label = ('current', 'previous')[lag]+'_'+subset+'_'+str(charge)
        entry = dict(reports=int(counts[i]), multiplicity=int(copies[i]))
        for k, name in enumerate(NAMES):
            limit = 2*copies[i]*hessian(name.removeprefix('loop_'))
            if not limit:
                # This contrast is exactly linear in the Gaussian errors.
                radius = np.sqrt(2*gradients[k, i]*tail)
            else:
                radius = np.min(gradients[k, i]/(2*PRICES)+(PRICES+limit)*tail)
            entry[name] = dict(total=float(totals[k, i]), radius=float(radius))
            if name in KINDS:
                entry[name]['transfer'] = float(transfer[k, i])
        result[label] = entry
    return result
