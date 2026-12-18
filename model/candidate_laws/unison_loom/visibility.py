"""Reading one repeated choice with one local loop, conditional on all the other choices."""
import json

import numpy as np
from scipy.special import ndtr, ndtri

from . import reader
from .latency import packet
from .loop_timing import mean
from .remote_loops import support
from .remote_trips import HERE, KEYS, Visits
from .repeated import choices, receivers, END


THRESHOLD = float((2*ndtri(.90))**2)


def accuracy(v):
    """Two equally likely means in white Gaussian noise with squared separation v."""
    return ndtr(np.sqrt(v)/2)


def compare(row,late,info,B,ledger,z,yes,raw,mask):
    start,edge = row['launch']
    changed = ledger.copy()
    changed[start-1:start+1,edge] += (1-2*int(row['sent']))*np.array([1,-1])
    no,err = mean(info,z,changed)
    diff = (yes-no)[:,mask]
    v = reader.S*np.sum(diff**2,axis=2)
    log = reader.S*np.sum(diff*(raw[:,mask]-no[:,mask]),axis=2)-v/2
    _,first = support(B,[row],len(ledger))
    time = np.arange(len(ledger))[:,None]
    front = first[mask]
    if np.any(abs(diff[time<front])>1.e-11) or front.max()>=len(ledger):
        raise ValueError('invalid exposure')
    through = len(ledger)-late+start
    focus = dict(first=time==front,equal=np.broadcast_to(time<through,v.shape),
                 full=np.ones_like(v,dtype=bool))
    hits = np.cumsum(v.sum(axis=1))>=THRESHOLD
    results = {}
    local = {}
    for label,use in focus.items():
        local[label] = np.sum(v*use,axis=0)
        stats = local[label]
        results[label] = dict(local_best=float(accuracy(stats.max())),
                              qualified=int((stats>=THRESHOLD).sum()),
                              combined=float(accuracy(stats.sum())),v=float(stats.sum()),
                              log_gain=float(log[use].sum()))
    return dict(start=start,error=err,pooled_label=int(hits.argmax()+1) if hits.any() else None,
                results=results),local


def trial(key):
    info,tape,_,ledger,_,_,_,B = packet(key)
    book = Visits(key)
    pairs,_,_ = choices(book)
    stations,masks = receivers(info,book,B,pairs)
    use = masks['main']
    j = ledger[:END]
    raw = tape['rate'][:len(j)]
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    yes,err = mean(info,z,j)
    reports = []
    selected = [s for s in stations if use[s['corner']]]
    for early,late in pairs:
        def arm(row):
            return compare(row,late['launch'][0],info,B,j,z,yes,raw,use)
        a,x = arm(early)
        b,y = arm(late)
        both = {}
        for label in x:
            joint = np.minimum(x[label],y[label])
            best = selected[joint.argmax()]
            both[label] = dict(count=int((joint>=THRESHOLD).sum()),
                         best=float(accuracy(joint.max())),home=best['home'],corner=best['corner'])
        reports.append(dict(source=early['path'][1],edge=early['launch'][1],
                            early=a,late=b,both=both))
    return dict(error=err,reports=reports,corners=int(use.sum()))


def summarize(runs):
    rows = [r for case in runs.values() for r in case['reports']]
    results = {}
    for label in ['first','equal','full']:
        arms = {}
        for k in ['early','late']:
            cases = [r[k]['results'][label] for r in rows]
            arms[k] = dict(best_loop=max(x['local_best'] for x in cases),
                           best_pooled=max(x['combined'] for x in cases),
                           local=sum(x['qualified'] for x in cases),
                           pooled=sum(x['v']>=THRESHOLD for x in cases),
                           wins=sum(x['log_gain']>0 for x in cases))
        results[label] = dict(arms,both=sum(r['both'][label]['count'] for r in rows),
                     sources=sum(r['both'][label]['count']>0 for r in rows),
                     both_pooled=sum(all(r[k]['results'][label]['v']>=THRESHOLD
                                           for k in ['early','late']) for r in rows))
    return results


def one_listener():
    """Four possible histories, one copy of a single loop and no other loop data."""
    key = 'L2-6093'
    info,tape,_,ledger,_,_,_,B = packet(key)
    book = Visits(key)
    pairs,_,_ = choices(book)
    early,late = next(p for p in pairs if p[0]['launch'][1]==474)
    home,corner = 133,159
    assert corner in info['faces'][home]
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    _,first = support(B,[early],END)
    d = int(first[corner])-early['launch'][0]
    truth = int(early['sent'])+2*int(late['sent'])
    calls = [early,late]
    values = []
    errors = []
    from .remote_trips import toggle
    for word in range(4):
        changed = [r for i,r in enumerate(calls) if (word^truth)>>i&1]
        alt = toggle(book,changed)
        if alt is None:
            raise ValueError('illegal pair')
        flux = ledger[:END].copy()
        i = alt.edge.index(474)
        for t in range(END):
            u,_,v,_,_ = alt.raw[t*alt.M+i]
            flux[t,474] = v-u
        y,err = mean(info,z,flux)
        values.append(y[:,corner])
        errors.append(err)
    x = np.stack(values)
    raw = tape['rate'][:END,corner]
    ll = -np.sum((x-raw)**2,axis=2)/6
    ll -= ll[0].copy()
    levels = np.cumsum(ll,axis=1)
    def episode(n):
        r = calls[n]
        w = r['launch'][0]
        other = truth^(1<<n)
        end = w+END-late['launch'][0]
        v = np.cumsum(np.sum((x[truth]-x[other])**2,axis=1)/3)
        crossing = np.flatnonzero(v[:end]>=THRESHOLD)
        return dict(offer=w,through=end,first_permitted=w+d+1,first_90=int(crossing[0]+1),
                    accuracy=float(accuracy(v[end-1])),scores=levels[:,end-1].tolist())
    return dict(sphere=key,source=early['path'][1],peer=early['path'][0],edge=474,
                home=home,corner=corner,d=d,truth=truth,errors=errors,
                early=episode(0),late=episode(1),readings=raw.tolist(),scores=levels.T.tolist())


if __name__=='__main__':
    cases = {k:trial(k) for k in KEYS}
    summary = summarize(cases)
    (HERE/'visibility.json').write_text(json.dumps(dict(runs=cases,total=summary,listener=one_listener()),
                            indent=2,allow_nan=False)+'\n')
    for label,value in summary.items():
        print(label,value)
