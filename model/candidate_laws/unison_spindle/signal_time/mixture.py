"""Centroid tests with a different mixture of response lags for each scalar meter."""
import numpy as np
from scipy.special import ndtri

from . import average, joint_delay, waveform

N = waveform.LENGTH
K = waveform.LIMIT
LAGS = np.arange(-K, K+1)
TARGET = np.column_stack((np.ones(len(LAGS)), LAGS))


def reader(background, pulse):
    """Two linear contrasts per window. Unknown gains and offsets may vary by column."""
    if pulse.shape != background.shape or pulse.ndim != 2 or len(pulse) != N+K:
        raise ValueError('incomplete records')
    b = background[:N]-background[:N].mean(axis=0)
    padded = np.pad(pulse, ((K, 0), (0, 0)))
    columns = []
    for k in LAGS:
        x = padded[K-k:K-k+N]
        columns.append(waveform.remove(x-x.mean(axis=0), b).T)
    h = np.stack(columns, axis=-1)
    g = h.transpose(0, 2, 1)@h
    vals = np.linalg.eigvalsh(g)
    keep = vals[:, 0] > 1.e-8*vals[:, -1]
    result = np.zeros((len(h), N, 2))
    if not keep.any():
        return result, 0
    z = h[keep]@np.linalg.solve(g[keep], np.broadcast_to(TARGET, (keep.sum(), *TARGET.shape)))
    check = h[keep].transpose(0, 2, 1)@z
    if np.max(abs(check-TARGET)) > 1.e-6:
        raise ArithmeticError('unstable moment calibration')
    variances = 3.*np.sum(z*z, axis=1)
    w = 1./(variances[:, 1]+K*K*variances[:, 0])
    result[keep] = (w/w.sum())[:, None, None]*z
    return result, int(keep.sum())


def record(background, pulse, observed):
    coeff, count = reader(background, pulse)
    flat = coeff.reshape(-1, 2)
    values = observed[:N].T.ravel()@flat
    if not np.isfinite(values).all():
        raise ValueError('invalid measurements')
    return values, 3.*(flat.T@flat), coeff, count, len(coeff)


def station(first, second, span):
    """Retain the covariance on any repeated meter answers."""
    (x, v, a, n, p), (y, w, b, m, q) = first, second
    cross = np.zeros((2, 2))
    if span < N:
        cross = 3.*np.einsum('nti,ntj->ij', a[:, span:], b[:, :N-span])
    return (np.stack([x, y]), np.stack([v, w]), float(v[1, 1]+w[1, 1]-2*cross[1, 1]),
            n+m, p+q, bool(n and m), cross)


def centroid(x, v, z):
    # Test the first moment minus candidate times gain. Include zero gain.
    coeff = np.array([[K, 1.], [-K, 1.]])
    test = coeff@(np.outer(x, x)-z*z*v)@coeff.T
    pad = 1.e-9*(1.+abs(test).max())
    parts = list(waveform.cover(-K, K, test[np.triu_indices(2)]-pad))
    if not parts:
        return None
    return [parts[0][0], parts[-1][1]]


def summary(series, marks):
    z = -ndtri(.001/(8*len(series)))
    cases = {}
    crossed = {}
    ratios = []
    sources = []
    total = variance = 0.
    kept = all_columns = 0
    complete = True
    for key, (span, groups) in series.items():
        changes = []
        bounds = []
        for sign, (x, v, var, used, full, valid, _) in zip([-1, 1], groups, strict=True):
            complete &= valid
            kept += used
            all_columns += full
            total += sign*(x[1, 1]-x[0, 1])/span
            variance += var/span**2
            a, b = [centroid(u, cov, z) for u, cov in zip(x, v, strict=True)]
            if a is None or b is None:
                raise ValueError(f'empty centroid on {key}')
            bounds.append([a, b])
            changes.append(np.array([b[0]-a[1], b[1]-a[0]]))
        near, far = changes
        cases[key] = bounds
        low, high = far-near[::-1]
        delta = marks[key]
        if not low <= delta <= high:
            crossed[key] = [float(low), float(high), int(delta)]
        ratios.append((span+far)/(span+near[::-1]))
        sources.append(delta/span)
    fixed = None
    if complete:
        value = total/len(series)
        width = -ndtri(.0005)*np.sqrt(variance)/len(series)
        fixed = [float(value-width), float(value+width)]
    return dict(columns=[kept, all_columns], mean_mark=float(np.mean(sources)),
                unit_gain=fixed, free_gain=average.interval(series),
                excluded=crossed, joint=joint_delay.assess(series, marks),
                ratio=np.exp(np.log(ratios).mean(axis=0)).tolist(), sets=cases)
