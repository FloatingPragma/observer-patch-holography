"""Test a radial proposal against held-out readings on the two original clocks."""
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from ..chime import delivery
from ..unison import observer
from ..unison_loom import carrier
from . import centred_order as order, growing_view as view, spread
from .clock import HERE

RADII = {'first': 0., 'half': .5, 'next': 1.}


def incoming(path, info):
    """Terminal delivery events of the named receivers. These include the local packet."""
    raw, tape, book = order.open_history('spindle', path)
    packets = list(observer.packets(raw, tape, book))
    gaps = {}
    for h in view.RECEIVERS:
        inbox, routes = delivery.receive(raw, packets, h)
        if [p['face'] for p in sorted(inbox, key=lambda x: x['home'])] != info['faces']:
            raise ValueError('different corner names')
        # Same routes as the seal replay. No angles or shortest paths enter.
        gaps[h] = np.array([t for _, t, _ in sorted(routes)])
    return gaps


def charts(info, gaps, unit):
    """Separate geometric proposal, with no detector outcomes as arguments."""
    faces = np.array(info['faces'])
    result = {}
    for h, arrival in gaps.items():
        centred = unit-unit[faces[h]].mean(axis=0)
        sight = spread.unit(centred)
        first = np.full(len(unit), len(faces))
        np.minimum.at(first, faces.ravel(), np.repeat(arrival, 3))
        if not np.array_equal(np.flatnonzero(first == 0), np.sort(faces[h])):
            raise ValueError('different local aperture')
        if not np.isfinite(sight).all() or first.max() == len(faces):
            raise ValueError('missing direction or arrival')
        proposals = {'shell': centred}
        for name, delay in RADII.items():
            # Normalize once by the common diameter in writes. Only scale changes.
            proposals[name] = (first+delay)[:, None]*sight*(2/23)
        result[h] = proposals
    return result


def consistency(positions):
    """Use every unordered pair of loop sites, including coincident positions."""
    a, b = view.RECEIVERS
    result = {}
    for name in positions[a]:
        x, y = (cdist(positions[h][name], positions[h][name]) for h in (a, b))
        scale = float(np.sum(x*y)/np.sum(y*y))
        diff = np.abs(x-scale*y)
        i, j = np.unravel_index(diff.argmax(), diff.shape)
        result[name] = dict(scale=scale, relative_error=float(np.linalg.norm(diff)/np.linalg.norm(x)),
                            example=[int(i),int(j)], lengths=[float(x[i,j]),float(y[i,j])])
    return result


def distances(p, events, incidence, charts_by_home):
    # Each launch has exactly two endpoints. Choose the nearer for each chart.
    endpoints = np.nonzero(abs(incidence))[1].reshape(-1,2)
    sources = endpoints[np.array(events)[:,1]]
    index = p.meter % incidence.shape[1]
    result = {}
    for h, proposals in charts_by_home.items():
        table = {}
        for name, xyz in proposals.items():
            travel = cdist(xyz, xyz)[sources].min(axis=1)
            table[name] = travel[p.launch, index].round(10)
        np.testing.assert_allclose(table['shell'], p.chord, atol=2.e-10, rtol=0.)
        result[h] = table
    return result


def read(part):
    base = HERE if part == 'fit' else HERE/'clock_replica'
    manifest = base/'manifest.json'
    if view.trial_booking.digest(manifest) != view.PINS[part]:
        raise ValueError('different archive')
    histories, geometry = {}, None
    for key, row in json.loads(manifest.read_bytes()).items():
        if not key.startswith('L2-'):
            continue
        info, tape, _ = view.clock_trial.read(base, key, row)
        arrivals = incoming(base/'records'/key, info)
        incidence = carrier.oriented(info)[0]
        unit = spread.unit(carrier.spatial(incidence)[0])
        positions = charts(info, arrivals, unit)
        test = consistency(positions)
        if geometry is not None and test != geometry:
            raise ValueError('different geometry')
        geometry = test
        events, panel = spread.measurements(info, tape, unit)
        if panel is None:
            raise ValueError('missing launches')
        personal = {h: np.isin(panel.meter % len(unit), info['faces'][h]) for h in view.RECEIVERS}
        histories[key] = panel, distances(panel, events, incidence, positions), personal
        print(part, key, len(events), flush=True)
    return histories, geometry


def learn(histories):
    p = spread.combine([row[0] for row in histories.values()])
    common = {m:view.fit(p, {}, m) for m in ('lag','arc','chord')}
    trained = {}
    for h in view.RECEIVERS:
        trained[h] = dict(common)
        for name in RADII:
            d = np.concatenate([row[1][h][name] for row in histories.values()])
            trained[h][name] = view.fit(p._replace(chord=d), {}, 'chord')
    return trained


def forecast(params, t, angles, chord, radii):
    """The test outcomes never enter this function."""
    from scipy.special import expit
    predictions = {}
    for name, (amplitude, latency, width, speed) in params.items():
        d = dict(lag=0., arc=angles, chord=chord, **radii)[name]
        predictions[name] = amplitude*expit((t-latency-speed*d)/width)
    return predictions


def score(histories, trained, h, local):
    results = {}
    for key, (p, d, aperture) in histories.items():
        yhat = forecast(trained[h], p.lag, p.arc, p.chord, d[h])
        keep = aperture[h] if local else ~aperture[h]
        q = spread.Panel(*(col[keep] for col in p))
        baseline = yhat['chord'][keep]
        scores = {name:view.score(q, baseline, pred[keep]) for name, pred in yhat.items()}
        scores['half_vs_lag'] = view.score(q, yhat['lag'][keep], yhat['half'][keep])
        scores['half_vs_arc'] = view.score(q, yhat['arc'][keep], yhat['half'][keep])
        scores['side_lag_vs_chord'] = view.score(q._replace(y=q.side, axis=q.cross),
                                                  baseline, yhat['lag'][keep])
        results[key] = dict(projections=len(q.y), readings=len(np.unique(q.meter)), scores=scores)
    total = {}
    for name in scores:
        group = [r['scores'][name] for r in results.values()]
        total[name] = dict(extra=sum(v['extra'] for v in group),
                           se=sum(v['se']**2 for v in group)**.5,
                           smaller=sum(v['extra'] < 0 for v in group))
    return dict(pooled=total, histories=results, readings=sum(r['readings'] for r in results.values()))


def report():
    fit, geometry = read('fit')
    trained = learn(fit)
    del fit
    check, other = read('check')
    if geometry != other:
        raise ValueError('geometry changed')
    results = {str(h): dict(local=score(check, trained, h, True),
                            remote=score(check, trained, h, False)) for h in view.RECEIVERS}
    return dict(manifests=view.PINS, geometry=geometry,
                trained={str(k):v for k,v in trained.items()}, results=results)


if __name__ == '__main__':
    result = report()
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
