"""An unknown photometric gain at each label, with and without the transfer map."""
from itertools import combinations
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2, norm, t, f

from . import moment_map as sky
from .law import HERE, BOOKINGS

CUT = norm.isf(.05 / (2 * 4 * 4))


def paired(meters):
    opening, close = meters
    data = close.copy()
    data[:-1] = (data[:-1]+opening[1:])/2
    return data, np.r_[np.full(len(data)-1, 1.5), 3.]


def mismatch(w, data, n):
    """Lower bound for every collection of positive degree multipliers."""
    a, b = data[:2*n].reshape(2, n, -1).mean(axis=1)*np.sqrt(n/1.5)
    frames = [sky.orthogonal(v) for v in w]
    losses = []
    for q in frames:
        x, y = a@q, b@q
        u, v, cross = x@x, y@y, max(0., x@y)
        losses.append(float((u+v-np.hypot(u-v, 2*cross))/2))
    s = np.column_stack(frames)
    # Use an upward margin on the computed spectral norm.
    top = float(np.linalg.norm(s, 2)**2 + 1.e-9)
    lower = sum(losses)/top
    return dict(losses=losses, top=top, lower=lower, upper=float(chi2.sf(lower, s.shape[1])))


def transfers(raw):
    code = raw[:, :, :3].astype(int)
    before, after = code//27, (code//3)%3
    if (np.any(before[:, :, 1:] != after[:, :, :-1])
            or np.any(before[1:, :, 0] != after[:-1, :, -1])):
        raise ValueError('broken local chain')
    return after[:, :, -1] - before[0, :, 0]


def whiten(w, expected):
    q, r = np.linalg.qr(w)
    pred = solve_triangular(r.T, expected.T, lower=True).T
    return q, pred


def forecast(info, w, raw, data, var, n):
    step = transfers(raw)
    positions = sky.bearings(info)
    means = [step@sky.basis(positions, ell) for ell in sky.DEGREES]
    q, pred = whiten(np.column_stack(w), np.column_stack(means))
    obs = data@q
    sd = np.sqrt(var[:, None])
    def contrast(x):
        return (x[n:2*n].mean(0)-x[:n].mean(0))*np.sqrt(n/3)
    y, m = contrast(obs), contrast(pred)
    # All contacts in a block pair have two electric readings.
    result = dict(writes=len(data), joint=sky.energy((obs-pred)/sd),
                  frozen=sky.energy(y), evolving=sky.energy(y-m),
                  change_norm=float(np.linalg.norm(m)),
                  observed_along_change=float((y@m)/np.linalg.norm(m)))
    return result, means


def memory(info, w, raw, meters, n):
    """Give the competing source a fresh amplitude per degree and per label."""
    code = raw[:, :, :3].astype(int)
    opening = 1-code[0, :, 0]//27
    late = (code[n:2*n, :, 2]//3)%3-1
    x = sky.bearings(info)
    q, r = np.linalg.qr(np.column_stack(w))
    obs = meters[0][n+1:2*n+1]@q
    def embed(load):
        pieces = np.zeros((n, len(w), q.shape[1]))
        for i, ell in enumerate(sky.DEGREES):
            pieces[:, i, ell**2-1:ell**2+2*ell] = load@sky.basis(x, ell)
        flat = pieces.reshape(-1, q.shape[1])
        return solve_triangular(r.T, flat.T, lower=True).T.reshape(pieces.shape)
    def score(target, rival):
        h = target.sum(axis=1)
        for k, vectors in enumerate(rival):
            u, s, _ = np.linalg.svd(vectors.T, full_matrices=False)
            active = u[:, s>1.e-10]
            h[k] -= active @ (active.T@h[k])
        scale = np.linalg.norm(h)
        if scale < 1.e-9:
            raise ValueError('unresolved template')
        return dict(expected=float(scale/np.sqrt(3)),
                    observed=float((h*obs).sum()/(scale*np.sqrt(3))),
                    leakage=float(np.max(np.abs((h[:, None, :]*rival).sum(axis=2)))))
    initial, current = embed(opening), embed(late)
    return dict(initial=score(initial, current), current=score(current, initial))


def relative(info, w, raw, meters):
    """Compare the two angular distributions, allowing any shared band gain."""
    length = len(raw)-1
    n = length//3
    o, c = meters
    y = (c[:-1]+o[1:])/2
    ref = ((c[:-1]-o[1:])/2)[n:length-n]
    code = raw[:, :, :3].astype(int)
    start = 1-code[0, :, 0]//27
    current = (code[:-1, :, 2]//3)%3-1
    x = sky.bearings(info)
    angles = []
    for ell, v in zip(sky.DEGREES, w):
        harmonics = sky.basis(x, ell)
        q, u = whiten(v, (start@harmonics)[None, :])
        _, z = whiten(v, current@harmonics)
        angles.append((ell, q, u, z))
    def test(k, ids):
        weight = np.zeros_like(y[ids])
        slopes = []
        for ell, q, u, z in angles:
            b = u+k**ell*z[ids]
            equal = u+z[ids]
            ss = (b*b).sum(axis=1)
            if ss.min() < 1.e-15:
                raise ValueError('ambiguous boundary')
            h = equal-b*(((b*equal).sum(axis=1))/ss)[:, None]
            np.testing.assert_allclose((h*b).sum(axis=1), 0., atol=1.e-10)
            slopes.extend(((1-k**ell)*(h*z[ids]).sum(axis=1)).tolist())
            weight += h@q.T
        if min(slopes) < -1.e-10:
            raise ValueError('inconsistent orientation')
        contrast = float((y[ids]*weight).sum())
        known = np.sqrt(1.5)*np.linalg.norm(weight)
        est = np.sqrt(np.mean(np.sum((ref@weight.T)**2, axis=1)))
        return dict(bound=k, labels=[int(ids.min()+1), int(ids.max()+1)],
                    z=float(contrast/known), statistic=float(contrast/est),
                    upper=float(t.sf(contrast/est, len(ref))))
    return dict(reference=[n+1, length-n], cut=float(t.isf(.05/16, len(ref))),
                tests=[test(k, ids) for ids in (np.arange(n), np.arange(length-n, length))
                       for k in (.5, 2.)])


def settings(w, means):
    """Choose two bands and weights before consulting electric observations."""
    panels = [whiten(v, m) for v, m in zip(w, means)]
    return [(q, p, np.linalg.norm(p, axis=1)) for q, p in panels]


def weights(pair, panels, var, ids):
    sizes = np.array([panels[j][2][ids] for j in pair])
    keep = sizes.min(axis=0) > 1.e-8
    if not np.any(keep):
        raise ValueError('no common sensitivity')
    ids, sizes = ids[keep], sizes[:, keep]
    noise = var[ids] / sizes**2
    weight = 1/noise.sum(axis=0)
    weight /= weight.sum()
    return ids, weight, np.sqrt(noise @ (weight*weight))


def select(panels, var):
    n = len(var)//3
    blocks = [np.arange(n), np.arange(len(var)-n, len(var))]
    trials = []
    for i, j in combinations(range(len(panels)), 2):
        windows = [weights((i, j), panels, var, ids) for ids in blocks]
        (x, y), (u, v) = [sd*CUT for _, _, sd in windows]
        if y >= 1 or u >= 1:
            continue
        limit = ((1+x)*(1+v)/((1-y)*(1-u)))**(1/(j-i))
        trials.append((float(limit), (i, j), windows))
    return min(trials, default=None)


def growth(panels, var, data, control=None):
    trial = select(panels, var)
    if trial is None:
        return None
    expected, pair, windows = trial
    cut = CUT
    if control is not None:
        length = len(control)
        n = length//3
        windows = [weights(pair, panels, var, ids) for ids in
                   (np.arange(n), np.arange(length-n, length))]
        reference = control[n:length-n]
        cut = float(t.isf(.05/32, len(reference)))
    rows = []
    for ids, w, errors in windows:
        estimates = []
        for i, j in enumerate(pair):
            q, pred, size = panels[j]
            direction = pred[ids] * (w/size[ids]**2)[:, None]
            estimates.append(float(np.sum((data[ids]@q)*direction)))
            if control is not None:
                projected = (reference@q) @ direction.T
                errors[i] = np.sqrt(np.mean(np.sum(projected**2, axis=1)))
        rows.append(dict(labels=(ids+1).tolist(), weights=w.tolist(), errors=errors.tolist(),
                         estimates=estimates))
    (x, y), (u, v) = [r['estimates'] for r in rows]
    (dx, dy), (du, dv) = [np.array(r['errors'])*cut for r in rows]
    gap = int(windows[1][0].min()-windows[0][0].max())
    degree_gap = pair[1]-pair[0]
    out = dict(cut=cut, degrees=[j+1 for j in pair], minimum_gap=gap, anticipated=expected, blocks=rows)
    if control is not None:
        out['reference'] = [n+1, length-n]
    if min(x+dx, y+dy, u+du, v+dv) <= 0:
        return dict(out, incompatible=True)
    lower = (max(0., x-dx)*max(0., v-dv)/((y+dy)*(u+du)))**(1/degree_gap)
    upper = None if y <= dy or u <= du else (((x+dx)*(v+dv))/((y-dy)*(u-du)))**(1/degree_gap)
    return dict(out, ratio=[float(lower), None if upper is None else float(upper)],
                max_log_rate=None if upper is None else float(np.log(upper)/gap))


def pooled(rows, name):
    ss = sum(r['forecast'][name]['square'] for r in rows.values())
    df = sum(r['forecast'][name]['df'] for r in rows.values())
    return dict(square=ss, df=df, upper=float(chi2.sf(ss, df)))


def diagnostics(info, w, raw, meters, data, var, n):
    # Exact sum in all gradient directions by dropping one redundant home.
    o, c = meters
    d = sky.balance.design(info)[0][:-1]
    delta = data@d.T-transfers(raw)[:, :-1]
    chol = np.linalg.cholesky(d@d.T)
    u = solve_triangular(chol, delta.T, lower=True).T
    full = u/np.sqrt(var[:, None])
    q = sky.orthogonal(np.column_stack(w))
    selected = full @ solve_triangular(chol, d@q, lower=True)
    # The complement's squared length is basis independent.
    return dict(difference=sky.energy((o[1:]-c[:-1])@q/np.sqrt(6)),
                gradient=sky.energy(full), common=sky.energy(selected[:2*n]),
                rest=dict(square=float(np.sum(full**2)-np.sum(selected**2)),
                          df=full.size-selected.size))


def analyze(level, n):
    rows = {}
    for l, seed in BOOKINGS:
        if l != level:
            continue
        key = f'L{l}-{seed}'
        info, raw = sky.delivery(key)
        w = sky.instrument(info)
        meters = sky.meter(info, raw)
        data, var = paired(meters)
        # Score a rigid shape BEFORE decoding the local changes.
        rigid = mismatch(w, data, n)
        fit, means = forecast(info, w, raw, data, var, n)
        diag = diagnostics(info, w, raw, meters, data, var, n)
        fit.update(diag)
        test = alt = None
        if level == 2:
            panels = settings(w, means)
            test = growth(panels, var, data)
            alt = growth(panels, var, data, (meters[0][1:]-meters[1][:-1])/2)
        rows[key] = dict(rigid=rigid, forecast=fit, scale=test, internal=alt,
                         sources=memory(info, w, raw, meters, n),
                         relative=relative(info, w, raw, meters) if level == 2 else None)
    lower = sum(row['rigid']['lower'] for row in rows.values())
    summary = {k: pooled(rows, k) for k in ('joint', 'frozen', 'evolving', 'common',
                                           'difference', 'gradient', 'rest')}
    df = 48*len(rows)
    d = summary['difference']
    return dict(records=rows, lower=lower, upper=float(chi2.sf(lower, df)),
                relative_tail=float(f.sf((lower/df)/(d['square']/d['df']), df, d['df'])),
                pooled=summary)


def collect():
    cal = json.loads((HERE/'clock_fit.json').read_text())['calibration']
    return dict(cut=float(CUT), phase=cal['theta'], direct=float(2*np.pi*cal['theta']/np.log(3)),
                primary=analyze(2, 21), short=analyze(1, 2))


if __name__ == '__main__':
    print(json.dumps(collect(), indent=2, allow_nan=False))
