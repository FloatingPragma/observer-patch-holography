"""Did a travelling hand turn while the adjoining meters reported a force?"""
import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial
from ..registration import fresh, local_turn, predict, replay, terminal
from . import journeys

LIMIT = np.log(36/.001)
NAMES = ('joint', 'vacancy', 'double')


def exposure(data, origin, roles, owner, contacts):
    """Match all the private quiet readings by their report and opening address."""
    counts = np.zeros_like(owner)
    take = (abs(contacts['role']) == 2) & ~contacts['moving']
    times, at = contacts['time'][take], contacts['address'][take]
    np.testing.assert_array_equal(owner[times, at], contacts['role'][take])
    np.add.at(counts, (times, at), 1)
    visiting = abs(roles) == 2
    coverage = np.zeros((len(data), 2), int)
    for i in np.flatnonzero(visiting):
        end, age = data['write'][i], data['age'][i]
        site = origin[i]
        if counts[end-1, site] or not np.all(owner[end-age:end, site] == roles[i]):
            raise ValueError('incompatible wake or wait')
        waits = counts[end-age:end-1, site]
        coverage[i] = np.count_nonzero(waits), waits.sum()
        counts[end-age:end, site] = 0
    if counts.any() or coverage[:, 1].sum() != take.sum():
        raise ValueError('a field reading has no matching hand')
    return coverage


def sample(record, contacts, angles):
    _, info, tape, h, alt = record
    mask = h != 0
    _, roles, owner, _ = journeys.select(info, mask)
    arg = info, (tape['lo']-tape['hi'])[:clock.STOP], mask[:clock.STOP].astype(int)
    d, stopped = [clock.design(*arg, stop_wait=flag) for flag in (False, True)]
    keep = d['write'] <= terminal.WIDTH
    d, stopped = d[keep], stopped[keep]
    if np.any(stopped['poly'][:, 2:]) or np.any(stopped['age'] != 1):
        raise ValueError('extra terminal turn')
    origin, tags = clock_trial.routes(info, reader.layout(info), d, mask[:len(owner)])
    np.testing.assert_array_equal(roles, owner[d['write']-1, origin])
    coverage = exposure(d, origin, roles, owner, contacts)
    selected = abs(roles) == 2
    np.testing.assert_array_equal(roles[selected], 2*tags[selected, 1])
    if not (tags[selected, 2] > 0).all():
        raise ValueError('lost the moving charge')
    # Replay the stopped hand with the other orientation and three trial angles.
    xy = np.vstack([angles, [.31, -1.42]])
    explicit = replay.direct(info, tape, xy, scale=mask[:len(owner)], all_signs=True)
    predicted = np.column_stack([predict.predict(stopped, a) for a in xy])
    np.testing.assert_allclose(explicit, predicted, atol=1.e-7, rtol=0.)
    bits = np.column_stack([s[d['write']-1, d['receiver']] > 0 for s in (h, alt)])
    terms = np.column_stack([stopped['poly'][:, :2], stopped['high']])
    # For one quiet report the ordinary polynomial has coefficients
    # (a,b+d,e). Stopping at the wait gives (a+d,b+e).
    held = selected & (d['age'] == 2) & (coverage[:, 0] > 0)
    a, e = d['poly'][held, 0], d['poly'][held, 2]
    split = np.column_stack([a, terms[held, 1]-e, terms[held, 0]-a, e, terms[held, 2]])
    np.testing.assert_allclose(split[:, 1]+split[:, 2], d['poly'][held, 1],
                               atol=1.e-10, rtol=0.)
    return dict(p=predict.predict(d[selected], angles[0]), terms=terms[selected],
                split=split,
                bits=bits[selected], charge=tags[selected, 1], moves=tags[selected, 2],
                age=d['age'][selected], coverage=coverage[selected],
                error=float(abs(explicit-predicted).max(initial=0.)))


def bound(rows, angles):
    """Score stopped alternatives at the frozen calibration and with unknown final phases."""
    bits = rows['bits']
    p = local_turn.interior(rows['p'])
    a, b, c = rows['terms'].T
    base = abs(a)**2+abs(b)**2+abs(c)**2
    z = 2*np.column_stack([a.conj()*b, a.conj()*c, b.conj()*c])
    use = local_turn.charges(rows['charge'])
    out = {label:dict(n=int(n)) for label, n in zip(NAMES, use.sum(axis=1), strict=True)}
    actual = np.where(bits, p[:, None], 1-p[:, None])
    phases = np.exp(-1j*angles)
    fixed = abs(a[:, None]+b[:, None]*phases[:, 0]+c[:, None]*phases[:, 1])**2
    alternative = np.where(bits, fixed, 1-fixed)
    value = use@(np.log(actual)-np.log(np.minimum(1., alternative+1.e-7)))
    for j, label in enumerate(NAMES):
        out[label]['fixed'] = dict(zip(fresh.ARMS, value[j].tolist(), strict=True))
    for model, cols in (('moves', ('charge', 'moves')), ('wait', ('charge', 'moves', 'age'))):
        keys = np.column_stack([rows[k] for k in cols])
        distinct, group = np.unique(keys, axis=0, return_inverse=True)
        group = group.ravel()
        q = local_turn.denominator(p, group, base, z)
        weight = (p-q)/(q*(1-q))
        _, high = local_turn.support(local_turn.moments(group, weight, z), 192)
        cost = np.bincount(group, weight*(base-q))+high
        score = use@(np.log(actual)-np.log(np.where(bits, q[:, None], 1-q[:, None])))
        split = local_turn.charges(distinct[:, 0])
        score -= (split@cost+1.e-6*(use@abs(weight))+1.e-6)[:, None]
        for j, label in enumerate(NAMES):
            out[label][model] = dict(groups=int(split[j].sum()),
                                     **dict(zip(fresh.ARMS, score[j].tolist(), strict=True)))
    return out


def summary(parts, angles):
    from . import turns
    data = {k:np.concatenate([p[k] for p in parts]) for k in parts[0] if k not in ('error', 'split')}
    split = np.concatenate([p['split'] for p in parts])
    wait = data['coverage'][:, 0] > 0
    return dict(error=max(r['error'] for r in parts), cutoff=float(LIMIT),
                turns=turns.estimate(data, split, angles),
                quiet=int((data['age']-1).sum()), paired=data['coverage'].sum(axis=0).tolist(),
                all=bound(data, angles), held=bound({k:v[wait] for k, v in data.items()}, angles))
