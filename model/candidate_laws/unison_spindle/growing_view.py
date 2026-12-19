"""Does growth of a receiver's journal predict changes in signal delay?"""
from collections import defaultdict
import json

import numpy as np
from scipy.optimize import minimize
from scipy.sparse.csgraph import shortest_path
from scipy.special import expit

from ..chime import delivery
from ..unison import observer
from ..unison_loom import carrier
from . import clock_trial, spread, trial_booking
from .clock import HERE

PINS = {'fit': trial_booking.ARCHIVE['spindle'],
        'check': 'e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c'}
RECEIVERS = (0, 319)
MODELS = ('lag', 'arc', 'chord', 'free', 'origins_0', 'origins_319',
          'entries_0', 'entries_319')


def overlaps(pairs):
    """Match the two copies of each first opening. No seam or neighbour IDs."""
    if pairs.ndim != 3 or pairs.shape[1:] != (3, 2) or not np.isfinite(pairs).all():
        raise ValueError('incomplete openings')
    copies = defaultdict(list)
    for i, row in enumerate(pairs):
        for pair in row:
            copies[tuple(pair)].append(i)
    links = np.zeros((len(pairs), len(pairs)), bool)
    for homes in copies.values():
        if len(homes) != 2:
            raise ValueError('unmatched or ambiguous pair')
        i, j = homes
        if i == j or links[i, j]:
            raise ValueError('self or duplicate contact')
        links[i, j] = links[j, i] = True
    return links


def census(gaps, length):
    """First active readings are at version one. Exclude initial roots."""
    distinct = np.bincount(gaps, minlength=length).cumsum()[:length]
    return dict(origins=distinct.tolist(), entries=distinct.cumsum().tolist())


def survey(path, info, signs, receipts):
    """Verify the overlap forecast against each receiver's sealed flood."""
    log = json.loads((path/'home.json').read_bytes())
    with np.load(path/'versions.npz') as f, np.load(path/'pass.npz') as g:
        packets = list(observer.packets(log, dict(g), dict(f)))
    ans = {}
    for h, receipt in zip(RECEIVERS, receipts, strict=True):
        inbox, routes = delivery.receive(log, packets, h)
        pairs = np.stack([np.stack((p['lo'][0], p['hi'][0]), axis=1)
                          for p in sorted(inbox, key=lambda p: p['home'])])
        links = overlaps(pairs)
        if [np.flatnonzero(row).tolist() for row in links] != list(map(sorted, info['neighbors'])):
            raise ValueError('opening pairs disagree with active parents')
        d = shortest_path(links, indices=h, directed=False, unweighted=True)
        observed = np.array([gap for _, gap, _ in sorted(routes)])
        if (not np.array_equal(d, observed)
                or receipt['last_receipt'] != info['passes']+int(d.max())):
            raise ValueError('forecast disagrees with sealed delivery')
        active = census(observed, min(info["passes"], spread.END))
        hands = np.bincount(observed, weights=(signs != 0).sum(axis=0)).astype(int)
        ans[str(h)] = dict(**active, final_packets=np.bincount(observed).cumsum().tolist(),
                           final_signs=hands.cumsum().tolist())
    return ans


def archive(part):
    base = HERE if part == 'fit' else HERE/'clock_replica'
    manifest = base/'manifest.json'
    if trial_booking.digest(manifest) != PINS[part]:
        raise ValueError('archive changed')
    data, panels = {}, {}
    for key, row in json.loads(manifest.read_bytes()).items():
        if not key.startswith('L2-'):
            continue
        info, tape, signs = clock_trial.read(base, key, row)
        views = survey(base/'records'/key, info, signs, row['receipts'])
        incidence, _ = carrier.oriented(info)
        xyz = spread.unit(carrier.spatial(incidence)[0])
        events, panel = spread.measurements(info, tape, xyz)
        if panel is not None:
            panels[key] = panel
        data[key] = dict(corners={str(h): info['faces'][h] for h in RECEIVERS},
                         writes=info['passes'], views=views, launches=events,
                         rows=0 if panel is None else len(panel.y),
                         meters=0 if panel is None else len(np.unique(panel.meter)))
        print(key, len(events), data[key]['meters'], flush=True)
    return data, panels


def features(model, k, arc, chord, views):
    """Distances at the launch write. Each column gets a fitted delay coefficient."""
    if model == 'free':
        return chord[:, None]*(np.digitize(k, (9, 17))[:, None] == np.arange(3))
    if model in ('lag', 'arc', 'chord'):
        distance = dict(lag=np.zeros_like(arc), arc=arc, chord=chord)[model]
    else:
        kind, who = model.split('_')
        n = np.asarray(views[who][kind])
        distance = chord*np.cbrt(n[k-1]/n[23])
    return distance[:, None]


def fit(panel, views, model):
    """Fit on the original four. Pool repeated settings only to speed optimization."""
    rows, inverse, counts = np.unique(
        np.column_stack([panel.k, panel.lag, panel.arc, panel.chord]), axis=0,
        return_inverse=True, return_counts=True)
    k, t, arc, chord = rows.T
    d = features(model, k.astype(int), arc, chord, views)
    total = np.bincount(inverse.ravel(), panel.y)

    def loss(params):
        amplitude, wait, width = params[:3]
        z = (t-wait-d@params[3:])/width
        f = expit(z)
        m = amplitude*f
        w = 2*(counts*m-total)/len(panel.y)
        dw = -w*m*(1-f)/width
        grad = np.r_[w@f, dw.sum(), dw@z, dw@d]
        return float(m@(counts*m-2*total)/len(panel.y)), grad

    sol = minimize(loss, [0.8, 10, 5]+[10]*d.shape[1], jac=True, method='L-BFGS-B',
                   bounds=[(.01, 3), (0, 50), (.5, 40)]+[(0, 80)]*d.shape[1],
                   options=dict(ftol=1.e-14, gtol=1.e-9))
    if not sol.success:
        raise ArithmeticError(sol.message)
    params = sol.x.round(6).tolist()
    if model == 'lag':
        params[3] = 0.
    return params


def predict(model, params, panel, views):
    d = features(model, panel.k, panel.arc, panel.chord, views)
    return params[0]*expit((panel.lag-params[1]-d@params[3:])/params[2])


def score(panel, reference, other):
    """Squared error of other minus reference. Pool original meter coefficients."""
    delta = other-reference
    extra = float(delta@(other+reference-2*panel.y))
    return dict(extra=extra, se=2*spread.uncertainty(panel, delta))


def calibrate(data, panels):
    train = spread.combine(list(panels.values()))
    ref = data['L2-6093']['views']
    return {name: fit(train, ref, name) for name in MODELS}


def evaluate(params, data, panels):
    rows = {}
    for key, p in panels.items():
        curves = {name: predict(name, values, p, data[key]['views']) for name, values in params.items()}
        rows[key] = {name: score(p, curves['chord'], other) for name, other in curves.items()}
        rows[key]['free_vs_arc'] = score(p, curves['arc'], curves['free'])
        rows[key]['free_vs_lag'] = score(p, curves['lag'], curves['free'])
        rows[key]['side_vs_zero'] = score(p._replace(y=p.side, axis=p.cross),
                                           np.zeros_like(p.y), curves['free'])
    pooled = {}
    for name in next(iter(rows.values())):
        vals = [r[name] for r in rows.values()]
        pooled[name] = dict(extra=sum(v['extra'] for v in vals),
                            se=sum(v['se']**2 for v in vals)**.5,
                            smaller=sum(v['extra'] < 0 for v in vals))
    return dict(pooled=pooled, by_history=rows)


def reach(held, panels, threshold, faces):
    """Same launches and meters over seven consecutive four-write windows."""
    from scipy.stats import norm
    groups = {'shared': None, **{str(h): corners for h, corners in faces.items()}}
    bins = 28
    cutoff = float(norm.isf(.05/(2*len(groups)*bins)))
    result = dict(cutoff=cutoff, threshold=threshold, windows=list(range(12, 40, 4)))
    for group, corners in groups.items():
        sums = np.zeros((4, bins))
        active = {}
        for key, panel in panels.items():
            use = ((panel.k+40 <= min(held[key]['writes'], spread.END)) & (panel.lag >= 12))
            if corners is not None:
                use &= np.isin(panel.meter % 162, corners)
            active[key] = len(np.unique(panel.launch[use]))
            if not use.any():
                continue
            p = spread.Panel(*(col[use] for col in panel))
            if p.steps.max() > 12:
                raise ValueError('support changes')
            cell = 4*((p.lag-12)//4)+np.minimum((2*p.chord).astype(int), 3)
            counts = np.bincount(cell, minlength=bins)
            if not np.all(counts.reshape(7, 4) == counts[:4]):
                raise ValueError('different populations')
            sums[0] += counts
            sums[1] += np.bincount(cell, weights=p.y, minlength=bins)
            sums[2] += np.bincount(cell, weights=p.side, minlength=bins)
            # Each reading may contribute several times inside a window.
            pair, ix = np.unique(cell*100000+p.meter, return_inverse=True)
            for axis in p.axis.T:
                coef = np.bincount(ix.ravel(), weights=axis)
                sums[3] += 3*np.bincount(pair//100000, weights=coef**2, minlength=bins)
        count, total, side, variance = sums.reshape(4, 7, 4)
        if np.min(count) == 0:
            raise ValueError('empty band')
        mean, sigma = total/count, np.sqrt(variance)/count
        above, below = mean-cutoff*sigma > threshold, mean+cutoff*sigma < threshold
        low = np.cumprod(above, axis=1).sum(1)/4
        high = (4-np.cumprod(below[:, ::-1], axis=1).sum(1))/4
        result[group] = dict(launches=active, counts=count[0].astype(int).tolist(),
                             response=mean.tolist(), se=sigma.tolist(), side=(side/count).tolist(),
                             radius_bounds=np.column_stack([low, high]).tolist(),
                             volume_bounds=np.column_stack([low**3, high**3]).tolist())
    return result


def change(panels, held, faces):
    """Longer exposures for the two receivers' own detectors. Match launch and corner."""
    result = {}
    for h in RECEIVERS:
        rows = {}
        for key, panel in panels.items():
            use = ((panel.k+40 <= min(held[key]['writes'], spread.END))
                   & np.isin(panel.meter % 162, faces[h])
                   & (panel.lag >= 12) & ((panel.lag < 20) | (panel.lag >= 32)))
            if not use.any():
                continue
            p = spread.Panel(*(col[use] for col in panel))
            early = p.lag < 20
            tag = p.launch*162+p.meter % 162
            np.testing.assert_array_equal(np.sort(tag[early]), np.sort(tag[~early]))
            weight = np.where(early, -1., 1.)
            rows[key] = dict(n=int(early.sum()), early=float(p.y[early].sum()),
                             late=float(p.y[~early].sum()), se=spread.uncertainty(p, weight),
                             side=float(weight@p.side),
                             side_se=spread.uncertainty(p._replace(axis=p.cross), weight))
        n = sum(r['n'] for r in rows.values())
        a, b, control = [sum(r[k] for r in rows.values())/n for k in ('early', 'late', 'side')]
        sd, sd_control = [sum(r[k]**2 for r in rows.values())**.5/n for k in ('se', 'side_se')]
        result[str(h)] = dict(pairs=n, early=a, late=b, difference=b-a, se=sd, side=control,
                              side_se=sd_control, by_history=rows)
    return result


def report():
    training, train = archive('fit')
    params = calibrate(training, train)
    held, test = archive('check')
    corners = next(iter(held.values()))['corners']
    if any(d['corners'] != corners for d in held.values()):
        raise ValueError('different apertures')
    aperture = {h: corners[str(h)] for h in RECEIVERS}
    return dict(change=change(test, held, aperture),
                reach=reach(held, test, params['chord'][0]/2, aperture),
                manifests=PINS, fit=training, parameters=params,
                check=held, scores=evaluate(params, held, test))


if __name__ == '__main__':
    result = report()
    (HERE/'growing_view.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result['scores']['pooled'], indent=2))
