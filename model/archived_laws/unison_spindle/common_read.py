"""Equalize a specified binary question on two successive local reports."""
import json
from math import sqrt

import numpy as np

from . import centre_delay as delay, centre_order as order, two_centres as tc
from .clock import HERE


def slots(shift, rate):
    """Nearest 319 date for each write at 0 in a trial conformal clock."""
    t = np.arange(tc.T, dtype=float)
    if rate == 0:
        other = t+shift
    else:
        optical = -np.expm1(-rate*t)/rate
        other = -np.log1p(-rate*(optical+shift))/rate
    j = np.floor(other+.5).astype(int)
    keep = (j >= 0) & (j < tc.T) & np.r_[True, np.diff(j) > 0]
    return np.column_stack([t[keep], j[keep]]).astype(int)


def extract(direction, labels, target):
    """Time-ordered rows on a whitened, centred record. Units are squared means."""
    shape = direction.shape
    d = direction.ravel()
    rows = np.zeros((len(labels), len(d)))
    reserve = np.zeros_like(d)
    left, first = 0., 0
    for j, last in enumerate(labels):
        stop = (last+1)*shape[1]
        if stop <= first:
            raise ValueError('need fresh reports')
        m = d[first:stop]
        size = float(m@m)
        total = left+size
        if target[j] < 0 or target[j] > total+1.e-10:
            raise ValueError('impossible requested precision')
        available = sqrt(left)*reserve
        available[first:stop] = m
        empty = np.zeros_like(d)
        if size:
            empty[first:stop] = ((m.reshape(-1, 2)[:, ::-1]*[-1, 1]).ravel()/sqrt(size))
        else:
            empty[first] = 1.
        if total:
            available /= sqrt(total)
            keep = min(1., target[j]/total)
            take, save = sqrt(keep), sqrt(1.-keep)
            rows[j] = take*available+save*empty
            reserve = save*available-take*empty
        else:
            rows[j] = empty
        first, left = stop, max(0., total-target[j])
    return rows


def matched(pair, y, dates):
    """The allocation of the signal and noise uses neither answer nor detector value."""
    m = (pair[1]-pair[0])/(2*sqrt(3))
    whitened = (y-pair.mean(axis=0))/sqrt(3)
    cumulative = np.cumsum(np.sum(m**2, axis=2), axis=1)
    common = np.minimum(cumulative[0, dates[:, 0]], cumulative[1, dates[:, 1]])
    increments = np.diff(common, prepend=0.)
    log_odds = []
    for r in range(2):
        P = extract(m[r], dates[:, r], increments)
        output = P@whitened[r].ravel()
        log_odds.append(float(2*np.sqrt(increments)@output))
    return 2*common, 2*cumulative[:, -1], np.array(log_odds)


def schedules(rec, i, estimate):
    arm = float(rec['design']['round_shift'][i])
    return dict(zero=(0., 0.), fitted=(estimate, 0.), reversed=(-estimate, 0.),
                round=(arm, 0.), expanding=(arm, .0001), contracting=(arm, -.0001))


def analyse(train_set, test_set):
    train = delay.areas(train_set, tc.T)
    beta = delay.fit(train, train, 'vector')[0]/train['gain']
    results, examples = {}, {}
    for r, pick in test_set:
        forecast = delay.design(r)[:, :4]@beta
        for i in np.flatnonzero(pick):
            for name, spec in schedules(r, i, forecast[i]).items():
                dates = slots(*spec)
                I, total, odds = matched(r['pair'][i], r['y'], dates)
                correct = (2*r['bits'][i]-1)*odds > 0
                results.setdefault(name, []).append([len(dates), I[-1], min(total),
                                                     correct[0], correct[1], correct.all()])
                if name not in examples:
                    examples[name] = dict(source=int(r['design']['sources'][i]),
                                          shift=float(spec[0]), first=(dates[0]+1).tolist(),
                                          last=(dates[-1]+1).tolist(), bit=int(r['bits'][i]),
                                          common=float(I[-1]), total=total.tolist(), odds=odds.tolist())
    summary = {}
    for key, rows in results.items():
        data = np.array(rows)
        count, common, limit, x, y, both = data.sum(0)
        summary[key] = dict(questions=len(rows), pairs=int(count), retained=float(common/limit),
                            mean_common=float(common/len(rows)), at_0=int(x), at_319=int(y),
                            both=int(both), example=examples[key])
    return summary


def report(entries):
    return dict(history={k: dict(decisions=order.decisions(r), reversal=order.witness(r))
                         for k, r in entries.items()},
                full=delay.trial(entries), earlier=delay.trial(entries, 36),
                matched=analyse(*delay.split(entries)))


if __name__ == '__main__':
    result = report(tc.collect())
    (HERE/'common_read.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['matched']['fitted'])
