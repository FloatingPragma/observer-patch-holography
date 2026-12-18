"""Read one phase on the very same hands that report the distributed opening."""
import json

import numpy as np
from scipy.special import logsumexp

from . import clock_fit as cf, flight_hand as fh
from .law import BOOKINGS, HERE


def sample(info,diff,mask,signs):
    fields = cf.design(info,diff)
    pick = fields[mask[fields['write']-1,fields['end']]]
    if len(pick)!=mask.sum() or pick['stay'].any():
        raise ValueError('missed crossing')
    d = np.empty(len(pick),dtype=cf.FIELDS+[('plus',bool)])
    for k in pick.dtype.names:
        d[k] = pick[k]
    d['plus'] = signs[pick['write']-1,pick['end']]>0
    return d


def panel(key):
    info,tape,signs,_,_,_,_,B = fh.flight.packet(key)
    targets = fh.seams(info,B,True)
    use = fh.select(info,B,fh.flight.tracks(key),targets)[:,:,0]>=2
    diff = (tape['lo']-tape['hi'])[:len(use)]
    choices,answer = fh.word(diff[0]/np.sqrt(12),targets)
    def design(first):
        x = diff.copy()
        x[0] = first*np.sqrt(12)
        return sample(info,x,use,signs)
    return ([design(row) for row in choices],answer,
            sample(info,diff,use,signs))


def summarize(upper,ref):
    hit = np.flatnonzero(upper>=ref-np.log(20)-1.e-7)
    if not len(hit) or 0 in hit or np.any(np.diff(hit)>1):
        raise ValueError('report disconnected or wrapped interval explicitly')
    bounds = [(float(hit[0])-.5)*cf.DT,(float(hit[-1])+.5)*cf.DT]
    return dict(radians=bounds,modular=[a/np.log(3) for a in bounds])


def run():
    rate = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    keys = [f'L{l}-{s}' for l,s in BOOKINGS if l==2]
    upper = np.zeros(cf.GRID)
    age_upper = upper.copy()
    scored,actual,answers = [],[],[]
    log_ref = 0.
    rows = {}
    for key in keys:
        candidates,truth,raw = panel(key)
        scores = np.array([cf.score(d,rate) for d in candidates])
        log_ref += logsumexp(scores)-np.log(len(scores))
        scored.append(scores-logsumexp(scores))
        # Audit with the actual contrasts added to the eight midpoint options.
        # Only the conditional null may use these unmasked settings.
        checks = candidates+[raw]
        upper += np.max([cf.curve(d,cf.GRID)[1] for d in checks],axis=0)
        age_upper += np.max([cf.curve(cf.triggered(d),cf.GRID)[1] for d in checks],axis=0)
        rows[key] = dict(n=len(raw),age_one=int(np.sum(raw['age']==1)),
            log_weights=scored[-1].tolist(),truth=truth,
            dephased=max(float(np.log(np.where(d['plus'],d['offset'],1-d['offset'])).sum())
                         for d in checks),
            zero=max(cf.score(d,0.) for d in checks))
        actual.append(raw)
        answers.append(truth)
    truth = np.concatenate(actual)
    actual_upper = float(cf.curve(cf.triggered(truth),cf.GRID)[1].max())
    return dict(rate=rate,reference=float(log_ref),counts=rows,
                word=fh.field_tag.randomization(scored,answers),
                envelope=summarize(upper,log_ref),unmasked=cf.fit(truth,rate),
                gains=dict(dephased=float(log_ref-sum(r['dephased'] for r in rows.values())),
                           zero=float(log_ref-sum(r['zero'] for r in rows.values())),
                           one_phase_per_trigger=float(log_ref-age_upper.max()),
                           disclosed_one_phase=cf.score(truth,rate)-actual_upper))


if __name__=='__main__':
    data = run()
    (HERE/'flight_clock.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k in ('word','envelope','unmasked','gains'):
        print(k,data[k])
