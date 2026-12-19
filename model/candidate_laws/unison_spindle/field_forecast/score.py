"""Score frozen forecasts conditional on the actual histories and the senders' readings."""

import numpy as np
from scipy.stats import chi2, norm

from .meters import BASIS, HOMES, WIDTH

ALPHA = .0001
CRITICAL = norm.isf(ALPHA/2)
ID = np.eye(3)[None]
REMOTE = np.arange(1, len(HOMES))
LOCAL = np.array([0])


def rank(cross, left, right):
    """Test rank zero and rank at most one on the two registered directions."""
    a, b, c = [BASIS.T@x@BASIS for x in (left, right, cross)]
    for gram in (a, b):
        low, high = np.linalg.eigvalsh(gram)
        if low <= 1.e-12*high:
            return None
    d = np.linalg.solve(np.linalg.cholesky(a), c)
    white = np.linalg.solve(np.linalg.cholesky(b), d.T).T
    squares = np.linalg.svd(white, compute_uv=False)**2
    return dict(squares=squares.tolist(), zero_bound=float(chi2.sf(squares.sum(), 4)),
                one_bound=float(chi2.sf(squares.min(), 2)))


def interval(value, error):
    width = CRITICAL*error
    return [float(value-width), float(value+width)]


def weights(n, start, u):
    """Aggregate coefficients at the original errors before forming any squares."""
    end = np.zeros((n, 3))
    span = np.zeros_like(end)
    end[start] = -u
    end[start+WIDTH] += u
    for j in range(WIDTH):
        span[start+j] += u
    return end, span


def matrices(panel, chart, u, targets, maps):
    m = panel.meters
    end, span = weights(len(m.close), panel.start, u)
    flatten = maps.transpose(1, 0, 2).reshape(3, -1)

    def combine(x):
        return x[:, targets].reshape(len(x), -1)@flatten.T

    # Collapse contacts and corners with their signs, including shared readings.
    electric = flatten@chart.select[targets].reshape(flatten.shape[1], -1)
    loops = flatten@chart.force[targets].reshape(flatten.shape[1], -1)
    return dict(electric=(end.T@combine(m.opening)-span.T@combine(m.gain),
                          3*(end.T@end), electric@electric.T),
                loop=(span.T@combine(m.impulse), (39/25)*(span.T@span), loops@loops.T))


def scalar(cross, left, right):
    return float(np.trace(cross)), float(np.sqrt(max(0., np.trace(left@right))))


def coefficient(panel, chart, u, targets, maps, keep):
    v = u*keep[:, None]
    energy = float(np.sum((v@maps)**2))
    ans = dict(windows=int(keep.sum()), norm2=energy)
    for name, triple in matrices(panel, chart, v, targets, maps).items():
        value, error = scalar(*triple)
        ans[name] = [value/energy, error/energy] if energy else None
    return ans


def compare_windows(panel, chart, u, targets, maps):
    early = coefficient(panel, chart, u, targets, maps,
                        (panel.length >= 69) & (panel.ordinal <= 31))
    late = coefficient(panel, chart, u, targets, maps, panel.ordinal >= 64)
    changes = {}
    for name in ('electric', 'loop'):
        a, b = early[name], late[name]
        changes[name] = (interval(a[0]-b[0], np.hypot(a[1], b[1]))
                         if a is not None and b is not None else None)
    return dict(early=early, late=late, difference=changes)


def baseline(panel, targets, keep):
    """Observed loss for a zero forecast, including all detector noise."""
    m = panel.meters
    t = panel.start[keep, None]
    opening = m.opening[t+WIDTH, targets]-m.opening[t, targets]
    electric = opening-sum(m.gain[t+j, targets] for j in range(WIDTH))
    loop = sum(m.impulse[t+j, targets] for j in range(WIDTH))
    return dict(electric=float(np.sum(electric**2)), loop=float(np.sum(loop**2)))


def evaluate(panel, chart, u, targets, maps, keep):
    v = u*keep[:, None]
    energy = float(np.sum((v@maps)**2))
    beginning = panel.start-panel.ordinal
    result = dict(windows=int(keep.sum()), starts=int(len(np.unique(beginning[keep]))),
                  norm2=energy)
    result['zero_loss'] = baseline(panel, targets, keep)
    for name, triple in matrices(panel, chart, v, targets, maps).items():
        value, error = scalar(*triple)
        result[name] = dict(gain=interval(2*value-energy, 2*error) if energy else None,
                            rank=rank(*triple))
    return result


def orientation(panel, chart, u, targets, maps):
    # Reflection preserves the energy. Only the linear difference is random.
    delta = maps@(2*np.outer(BASIS[:, 1], BASIS[:, 1]))
    ans = {}
    for name, triple in matrices(panel, chart, u, targets, delta).items():
        value, error = scalar(*triple)
        ans[name] = interval(2*value, 2*error) if error else None
    return ans


def scores(panel, chart):
    forecasts = panel.forecast
    data, reversal, changes = {}, {}, {}
    outward = forecasts.send[:, 0]
    inward = [forecasts.send[:, k]@chart.maps[k-1].T for k in REMOTE]
    all_rows = panel.ordinal >= WIDTH
    groups = [('local', forecasts.here, LOCAL, ID), ('out', outward, REMOTE, chart.maps),
              ('in', sum(inward), LOCAL, ID)]
    for name, u, targets, maps in groups:
        for first in (WIDTH, 64):
            keep = panel.ordinal >= first
            for selection, mask in [('all', keep), ('quiet', keep & panel.quiet(targets))]:
                key = f'{name}_{first}_{selection}'
                data[key] = evaluate(panel, chart, u, targets, maps, mask)
        changes[name] = compare_windows(panel, chart, u, targets, maps)
        if name != 'local':
            reversal[name] = orientation(panel, chart, u, targets, maps)
            part, dim = panel.remove_history(u, targets)
            check = evaluate(panel, chart, part, targets, maps, all_rows)
            data[name+'_partial'] = dict(check, removed_rank=dim)
    for k in REMOTE:
        outside = outward@chart.maps[k-1]
        data[f'0_to_{HOMES[k]}'] = evaluate(panel, chart, outside, [k], ID, all_rows)
        data[f'{HOMES[k]}_to_0'] = evaluate(panel, chart, inward[k-1], LOCAL, ID, all_rows)
    return dict(panels=data, reflected_difference=reversal, coefficients=changes)
