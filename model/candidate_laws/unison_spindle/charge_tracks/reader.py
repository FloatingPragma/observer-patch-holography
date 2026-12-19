"""Join the two electric readings to the same arrivals without selecting on hand signs."""
from collections import Counter

import numpy as np

from ...unison_loom import reader
from .. import clock, clock_trial
from ..registration import fresh, predict
from ..reunion_clocks import report
from . import detector, unsigned

LIMIT = np.log(12/.001)


def arrivals(info, tape, h, alt, tracks):
    mask = h != 0
    np.testing.assert_array_equal(mask, alt != 0)
    # Use only the shared firing pattern until both forecasts have been formed.
    mask = mask[:clock.STOP]
    planned = clock.design(info, (tape['lo']-tape['hi'])[:clock.STOP], mask.astype(int))
    source, tags = clock_trial.routes(info, reader.layout(info), planned, mask)
    index = np.cumsum(mask).reshape(mask.shape)-1
    selected, owners = [], []
    for owner, path in enumerate(tracks):
        hops = Counter(t for t, _ in path.moves)
        start = path.origin
        for t, end in dict(path.moves).items():
            if t > len(mask) or (t == path.end and path.reason != 'stop'):
                break
            if end != start:
                k = index[t-1, end]
                if (not mask[t-1, end] or source[k] != start or tags[k, 1] != path.sign
                        or tags[k, 2] != hops[t]):
                    raise ValueError('incompatible arrival')
                selected.append(k)
                owners.append(owner)
            start = end
    if len(set(selected)) != len(owners):
        raise ValueError('reused answer')
    d = planned[selected]
    wait = tags[selected, 0]
    age = d['age']
    answers = np.zeros((len(d), 2))
    for j, (angles, signs) in enumerate(zip(report.settings(), (h, alt), strict=True)):
        x, y = angles
        p = predict.predict(d, angles)
        r = np.exp(-1j*x*wait/age)
        triplet = np.polynomial.polynomial.polyval(r, d['poly'].T, tensor=False)
        q = abs(triplet+d['high']*np.exp(-1j*y*wait))**2
        plus = signs[d['write']-1, d['receiver']] > 0
        den = np.minimum(1., np.where(plus, q, 1-q)+1.e-7)
        if not (den > 0).all():
            raise ValueError('invalid rival forecast')
        answers[:, j] = np.where(age == wait, 0., np.log(np.where(plus, p, 1-p)/den))
    own = np.asarray(owners, int)
    output = []
    for i in range(len(tracks)):
        keep = own == i
        values = answers[keep].sum(axis=0).tolist()
        output.append(dict(arrivals=int(keep.sum()), different=int(np.sum(keep & (age != wait))),
                           **dict(zip(fresh.ARMS, values, strict=True))))
    return output


def panel(record, *, unsigned_control=False):
    key, info, tape, h, alt = record
    if info['passes'] < detector.START:
        return key, None
    if unsigned_control:
        control = unsigned.replay(info, tape)
    tracks, fields = detector.read(info, tape)
    if unsigned_control:
        unsigned.check(control, tracks, fields)
    signs = arrivals(info, tape, h, alt, tracks) if tracks else []
    return key, [dict(home=p.origin, sign=p.sign, reason=p.reason, end=p.end,
                      moves=len(p.moves), hand=g, **f)
                 for p, f, g in zip(tracks, fields, signs, strict=True)]


def clocks(tracks):
    result = {}
    for name, charges in [('joint', (-1, 1)), ('vacancy', (-1,)), ('double', (1,))]:
        hands = [r['hand'] for r in tracks if r['sign'] in charges]
        result[name] = dict(tracks=len(hands), with_arrival=sum(h['arrivals'] > 0 for h in hands),
                            **{k:sum(h[k] for h in hands) for k in ('arrivals', 'different', *fresh.ARMS)})
    return result


def summarize(panels):
    runs = list(panels)
    if len(set(k for k, _ in runs)) != len(runs):
        raise ValueError('reused preparation')
    lines = [dict(key=k, **r) for k, paths in runs if paths for r in paths]
    tests = sum(r[m]['split'] for r in lines for m in detector.NAMES)
    result = dict(starts=len(runs), short=[k for k, paths in runs if paths is None],
                  cohort=len(lines), moving=sum(bool(r['moves']) for r in lines),
                  endings=dict(Counter(r['reason'] for r in lines)), tests=tests,
                  cutoff=float(LIMIT), all_paths=clocks(lines))
    for name in detector.NAMES:
        chosen = [r for r in lines if r[name]['repeat']]
        confirmed = [r for r in chosen if tests*r[name]['tail'] <= .001]
        counts = {k:sum(r[name][k] for r in lines) for k in ('measured','full','split','repeat')}
        result[name] = dict(**counts, confirmed=len(confirmed),
                            endings=dict(Counter(r['reason'] for r in confirmed)),
                            repeats=clocks(chosen), checked=clocks(confirmed),
                            tracks=[[r['key'], r['home'], r['sign'], r['end'], r['reason'],
                                     tests*r[name]['tail']] for r in chosen])
    return result
