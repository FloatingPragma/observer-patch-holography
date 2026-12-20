"""Settlement votes, projection tests and inversion of the response centroid."""

import numpy as np
from scipy.stats import binomtest, chi2, norm

from . import onset, survey

ALPHA = .0005
VARIANCE = {'loop': 3., 'electric': 1.5}
WINDOWS = (19, 23)


def decision(left, right, y, sign, early):
    """Use one bit per settlement. Zero denotes an exact tie."""
    half = (left-right)/2
    delta = y-(left+right)/2
    peak = np.argmax(np.sum(half**2, axis=1))
    w = half-half.mean(axis=0)
    return (int(sign*np.sign(np.sum(w*delta))),
            int(sign*np.sign(half[peak]@delta[early])))


def votes(placement, plus, minus, tape, sign):
    length = survey.BLIND
    actual = survey.measured(tape, length)
    close = tape['close'][:length]
    following = (tape['lo'][1:length+1]+tape['hi'][1:length+1])/2
    scores = {}
    for d in (2, 3):
        site = placement.at[d]
        left, right = site.read(plus), site.read(minus)
        outcomes = site.read(actual)
        outcomes['close'] = close@site.circulation.T
        outcomes['opening'] = following@site.circulation.T
        for instrument, y in outcomes.items():
            key = 'loop' if instrument == 'loop' else 'electric'
            choices = onset.choices(left[key], right[key], y, sign) if key == instrument else None
            scores[f'{d}_{instrument}'] = (decision(left[key], right[key], y, sign, d-2), choices)
    return scores


def tally(cases):
    def result(bits, control):
        ties = int(np.count_nonzero(bits == 0))
        n = len(bits)-ties if control else len(bits)
        wins = int(np.count_nonzero(bits > 0))
        tail = 'two-sided' if control else 'greater'
        prob = float(binomtest(wins, n, alternative=tail).pvalue) if n else None
        return dict(n=n, correct=wins, ties=ties, p=prob)

    summary = {}
    for key in cases[0] if cases else ():
        pairs, choices = zip(*(row[key] for row in cases), strict=True)
        full, early = np.asarray(pairs).T
        summary[key] = dict(vote=result(full, False), early=result(early, True))
        if choices[0] is not None:
            summary[key]['onset'] = onset.blind(choices)
    return summary


def centred(x):
    return (x-x.mean(axis=0)).ravel()


def residual(p, alternatives):
    a = np.column_stack([centred(x) for x in alternatives])
    b = centred(p)
    w = b-a@np.linalg.lstsq(a, b, rcond=None)[0]
    # Do not amplify roundoff when the nominal direction lies in the span.
    if np.linalg.norm(w) <= 1.e-11*np.linalg.norm(b):
        return np.zeros_like(w)
    return w


def moments(p, n, y, variance):
    """Total, first moment and the three distinct entries of their covariance."""
    a = np.diff(p-n, axis=0)
    t = np.arange(1, len(p))
    q = np.sum(a*np.diff(y-n, axis=0), axis=1)
    w = -np.diff(a, axis=0, prepend=0., append=0.)
    u = -np.diff(a*t[:, None], axis=0, prepend=0., append=0.)
    return [q.sum(), t@q, variance*np.sum(w*w), variance*np.sum(w*u), variance*np.sum(u*u)]


def statistics(p, n, y, variance, late=None):
    """Sufficient sums for one start. Each alternative has its own gain."""
    if p.shape != y.shape or n.shape != p.shape or len(y) != survey.FULL:
        raise ValueError('incomplete comparison')
    w = residual(p, [n] if late is None else [n, late])
    error = y-p
    totals = [w@centred(y), w@centred(error), variance*(w@w),
              np.sum(error**2)/variance, y.size]
    for end in WINDOWS:
        s = slice(0, end+1)
        totals.extend(moments(p[s], n[s], y[s], variance))
    if not np.isfinite(totals).all():
        raise ValueError('nonfinite comparison')
    return totals, onset.contributions(p, n, y, variance)


def paths(placement, tape, nominal, changes):
    measured = survey.measured(tape, survey.FULL)
    sender = placement.at[0].read(measured)
    rows = {}
    for d, (actual, other, absent, late) in changes.items():
        remote = placement.at[d].read(measured)
        for key, variance in VARIANCE.items():
            p = actual[key]
            rows[f'{d}_{key}_out'] = statistics(
                p, (p+other[key])/2, remote[key], variance)
            rows[f'{d}_{key}_back'] = statistics(
                nominal[key], absent[key], sender[key], variance, late[key])
    return rows


def nonpositive(a, b, c):
    """All real x with a*x²+b*x+c ≤ 0. None represents an infinite end."""
    if a == 0:
        if b == 0:
            return [[None, None]] if c <= 0 else []
        return [[None, -c/b]] if b > 0 else [[-c/b, None]]
    disc = b*b-4*a*c
    if disc < 0:
        return [[None, None]] if a < 0 else []
    if disc == 0:
        root = -b/(2*a)
        return [[None, None]] if a < 0 else [[root, root]]
    q = -.5*(b+np.copysign(np.sqrt(disc), b))
    lo, hi = sorted((q/a, c/q))
    return [[lo, hi]] if a > 0 else [[None, lo], [hi, None]]


def centroid(values):
    total, moment, var, cov, second = values
    z2 = norm.isf(ALPHA/2)**2
    cover = nonpositive(total**2-z2*var, 2*(z2*cov-total*moment), moment**2-z2*second)
    return dict(moments=values, log_positive=float(norm.logsf(total/np.sqrt(var))) if var else None,
                centre=moment/total if total else None, cover=cover)


def pooled(cases):
    results = {}
    for key in cases[0] if cases else ():
        totals, early = zip(*(row[key] for row in cases), strict=True)
        values = np.sum(totals, axis=0).tolist()
        signal, error, variance, loss, df = values[:5]
        tests = None
        if variance > 0:
            z, check = signal/np.sqrt(variance), error/np.sqrt(variance)
            tests = dict(z=z, log_p=norm.logsf(z), nominal_z=check, nominal_p=2*norm.sf(abs(check)))
        reading = dict(terms=values[:3], projection=tests, loss=loss, df=int(df),
                       chi_p=2*min(chi2.cdf(loss, df), chi2.sf(loss, df)))
        for j, end in enumerate(WINDOWS, start=1):
            reading[str(end)] = centroid(values[j*5:j*5+5])
        reading['onset'] = onset.disclosed(early)
        results[key] = reading
    return results
