"""Two chains of actual signs and proposed electrical clocks at the same openings."""
import numpy as np

from ...unison_loom import reader
from .. import clock, overlap_clock
from ..registration import fresh, intervals, predict, replay, terminal
from . import audit

PANEL = ('other', 'home', 'traveller')
MODELS = [label+kind for label in ('current_', 'previous_')
          for kind in ('endpoint', 'integrated', 'unit_endpoint', 'unit_integrated')]
COVER = np.log(4/.001)
LIMIT = np.log(len(MODELS)*len(fresh.ARMS)*len(PANEL)/.001)


def scales(info, tape, mask, edges):
    """Report-local alternatives. Normalize over the same homes and prefix."""
    estimate = reader.replay(info, tape, mask, stop=terminal.WIDTH)['electric']
    kick = np.diff(estimate, axis=0, prepend=np.zeros_like(estimate[:1]))
    power = (kick[:, edges]**2).sum(axis=2)
    last = np.vstack([np.zeros_like(power[:1]), power[:-1]])
    shifts = [np.ones_like(power)]
    for x in (power, last):
        rates = overlap_clock.periods(x)
        shifts.extend(rates[k] for k in ('endpoint', 'integrated', 'unit_endpoint', 'unit_integrated'))
    return np.stack(shifts, axis=2)


def compare(info, tape, h, alt, angles, roles, owner, edges):
    """Freeze the unit-load forecast before using answers from either arm."""
    mask = h != 0
    if not np.array_equal(mask, alt != 0):
        raise ValueError('different detector exposures')
    controls = tape['lo'][:clock.STOP]-tape['hi'][:clock.STOP]
    d = clock.design(info, controls, mask[:clock.STOP].astype(int))
    d = d[d['write'] <= terminal.WIDTH]
    audit.origins(info, d, mask, owner, roles)
    expected = np.stack([predict.predict(d, xy) for xy in angles], axis=-1)
    scale = scales(info, tape, mask, edges)
    raw = replay.direct(info, tape, np.tile(angles, (scale.shape[2], 1)),
                        scale=np.repeat(scale, len(angles), axis=2), all_signs=True)
    chances = raw.reshape(len(d), scale.shape[2], len(angles))
    np.testing.assert_allclose(expected, chances[:, 0], rtol=0., atol=1.e-7)
    if not np.all((chances >= 0) & (chances <= 1+1.e-7)):
        raise ArithmeticError('invalid sign prediction')
    control = audit.replay(info, tape, angles, mask)
    np.testing.assert_allclose(chances, control, rtol=0., atol=1.e-7)
    error = max(float(abs(chances[:, 0]-expected).max(initial=0.)),
                float(abs(chances-control).max(initial=0.)))
    answers = np.stack([a[:terminal.WIDTH][mask[:terminal.WIDTH]] > 0 for a in (h, alt)], axis=1)
    matched = roles != 0
    # Round the rival probability towards a larger probability of the observed answer.
    actual = np.where(answers, expected, 1-expected)
    rivals = np.where(answers[:, None, :], chances[:, 1:], 1-chances[:, 1:])
    if not np.all((actual > 0) & (actual <= 1)):
        raise ArithmeticError('invalid fixed forecast')
    score = np.log(actual[:, None, :])-np.log(np.minimum(rivals+1.e-7, 1.))
    totals = np.stack([score[abs(roles) == i].sum(axis=0) for i in range(len(PANEL))])
    moments = audit.moments(expected[matched, None, :], chances[matched, 1:])
    return dict(data=d[matched], bits=answers[matched], roles=roles[matched],
                scores=totals, sizes=np.bincount(abs(roles), minlength=len(PANEL)),
                error=error, moments=moments)


def summary(rows, angles):
    data, bits, roles = [np.concatenate([row[k] for row in rows]) for k in ('data', 'bits', 'roles')]
    scores = sum(r['scores'] for r in rows)
    power = audit.ceiling(sum(r['moments'] for r in rows))
    out = dict(n=sum(r['sizes'] for r in rows).tolist(), order=PANEL, cutoff=float(LIMIT),
               max_error=max(r['error'] for r in rows))
    for j, law in enumerate(fresh.ARMS):
        item = dict(matched_ceiling=dict(zip(MODELS, power[:, j].tolist(), strict=True)))
        for i, group in enumerate(PANEL):
            item[group] = dict(against=dict(zip(MODELS, scores[i, :, j].tolist(), strict=True)))
            if i:
                use = abs(roles) == i
                region = intervals.spectral_cover(data[use], bits[use, j], angles[j], limit=COVER)
                item[group].update(region, reports=int(data['age'][use].sum()))
        if item['home']['reports'] != item['traveller']['reports']:
            raise ValueError('unmatched elapsed reports')
        item['traveller_over_home'] = intervals.rate_ratio(item['home']['cover'],
                                                          item['traveller']['cover'])
        out[law] = item
    return out
