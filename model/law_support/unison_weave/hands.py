"""Reconstruct each measured path from delivered contacts. No private amplitudes."""
import json
from collections import namedtuple

import numpy as np

from ..chime import ports, sphere
from ..unison import versions
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive
from .law import HERE, BOOKINGS, setup, PLUS, TEST


Sample = namedtuple('Sample','write start end age crossings angles')


def paths(info,tape,signs,carry=True):
    """Follow both endpoint lists at each ordered contact. A reset ends one sample."""
    n = len(info['faces'])
    t = info['passes']
    codes = sphere._codes(info).reshape(n,t,3)
    visits,pairs,edge,port = setup(info)
    contrasts = ((tape['lo']-tape['hi'])*np.sqrt(arc.S)/2)[:,edge]
    sides = port[edge]
    i,j = np.array(pairs).T
    slots = [visits[a].index(b) for a,b in pairs]
    words = codes[i,:,slots].T.astype(int)
    x,y,f = words//27,words//9%3,words//3%3
    moves = ((x+y)%2==1)&(f!=x)
    ask = (codes//27!=codes//3%3).any(axis=2).T
    if not np.array_equal(ask,signs!=0):
        raise ValueError('missing read')
    trail = [[] for _ in range(n)]
    origin = list(range(n))
    count = [0]*n
    reset = [0]*n
    samples = []
    for time,(zs,changes) in enumerate(zip(contrasts,moves,strict=True),1):
        for (a,b),p,z,move in zip(pairs,sides,zs,changes,strict=True):
            trail[a].append((p,z))
            trail[b].append((p,-z))
            if carry and move:
                # The record follows the moved word, not the address.
                trail[a],trail[b] = trail[b],trail[a]
                origin[a],origin[b] = origin[b],origin[a]
                count[a],count[b] = count[b]+1,count[a]+1
        for site in np.flatnonzero(ask[time-1]):
            samples.append(Sample(time,origin[site],int(site),time-reset[origin[site]],
                                  count[site],trail[site]))
            trail[site] = []
        # Every participant in an exchange is reset, including on a return.
        for site in np.flatnonzero(ask[time-1]):
            origin[site],count[site],reset[site] = int(site),0,time
    return samples


def evolved(samples,choice='full'):
    """Use the projector polynomial for each delivered angle, on the measured path."""
    q = np.tile(PLUS,(len(samples),1))
    # The central phase commutes with every port and exchange.
    q[:,3:] *= np.exp(-1j*versions.THETA*np.array([s.age for s in samples]))[:,None]
    if choice=='plain':
        return q
    if choice not in ('full','one','magnitude','reverse','twisted','untilted'):
        raise ValueError(choice)
    # Sort by length so only live arms enter the matrix operation.
    ix = np.argsort([len(s.angles) for s in samples])[::-1]
    arms = [samples[i].angles for i in ix]
    q = q[ix]
    left = len(ix)
    k = 0
    while left:
        while left and len(arms[left-1])<=k:
            left -= 1
        if not left:
            break
        zix = -1-k if choice=='reverse' else k
        c,z = zip(*(word[zix] for word in arms[:left]))
        p = np.zeros(left,int) if choice=='one' else np.array(c)
        a = np.array(z)
        if choice=='magnitude':
            a = np.sign(a)*np.sqrt(2/np.pi)
        # The Hermitian generator has spectrum 0,+1,-1.
        H = ports.H[p]
        if choice=='twisted':
            H = -ports.Q[p]
        if choice=='untilted':
            H = ports.P[p]
        v = np.einsum('nij,nj->ni',H,q[:left])
        q[:left] += (1j*np.sin(a)[:,None]*v+
                     (np.cos(a)-1)[:,None]*np.einsum('nij,nj->ni',H,v))
        k += 1
    return q[np.argsort(ix)]


def probability(samples,choice='full'):
    psi = evolved(samples,choice)
    analyzer = TEST[[s.end%2 for s in samples]]
    if choice=='plain':
        # Exact special angles make some outcomes impossible.
        turns = np.array([(s.age+3*(s.end%2))%12 for s in samples])
        return np.where(turns==0,1.,np.where(turns==6,0.,np.cos(np.pi*turns/12)**2))
    return np.clip(np.abs(np.sum(analyzer.conj()*psi,axis=1))**2,0.,1.)


def metrics(obs,pred):
    p = np.where(obs,pred,1-pred)
    nbad = int((p==0).sum())
    return dict(impossible=nbad,logp=None if nbad else float(np.log(p).sum()),
                squared=float(np.sum((obs.astype(float)-pred)**2)),mean=float(np.sum(pred)),
                variance=float(np.sum(pred*(1-pred))))


def trial(folder):
    info,tape,signs,receipts = receive(folder)
    if (tape['rate'][:,:,3].any() or
        (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('different assembly')
    samples = paths(info,tape,signs)
    observed = signs[signs!=0]>0
    assert all(signs[s.write-1,s.end]!=0 for s in samples)
    carried = np.array([s.crossings>0 for s in samples],bool)
    other = np.array([s.end!=s.start for s in samples],bool)
    pred = {k:probability(samples,k) for k in
            ('full','plain','reverse','one','magnitude','twisted','untilted')}
    local = paths(info,tape,signs,False)
    pred['stay'] = probability(local)
    pred['fixed_clock'] = probability(local,'plain')
    assert np.allclose(pred['stay'][~carried],pred['full'][~carried],rtol=0.,atol=1.e-11)
    groups = {}
    for key,mask in [('all',np.ones_like(carried)),('carried',carried),('remote',other),
                     ('four',np.array([s.age>=4 for s in samples],bool))]:
        groups[key] = dict(n=int(mask.sum()),plus=int(observed[mask].sum()),
                 models={k:metrics(observed[mask],v[mask]) for k,v in pred.items()})
    return dict(key=folder.name,digest=receipts[0]['active_sha256'],groups=groups)


def summary(trials,base):
    result = {}
    for key in trials[0]['groups']:
        cases = [row['groups'][key] for row in trials]
        n = sum(t['n'] for t in cases)
        pos = sum(t['plus'] for t in cases)
        def logp(m):
            values = [t['models'][m]['logp'] for t in cases]
            return None if None in values else sum(values)
        value = logp('full')
        score = {}
        for name in cases[0]['models']:
            stats = [t['models'][name] for t in cases]
            score[name] = dict(loss=None if logp(name) is None else value-logp(name),
                impossible=sum(t['impossible'] for t in stats),
                brier=sum(t['squared'] for t in stats)/n if n else None,
                mean=sum(t['mean'] for t in stats),variance=sum(t['variance'] for t in stats))
        score['constant'] = dict(loss=value-pos*np.log(base)-(n-pos)*np.log1p(-base),
                                   brier=(pos*(1-base)**2+(n-pos)*base**2)/n if n else None)
        result[key] = dict(n=n,plus=pos,models=score)
    return result


def run():
    rows = [trial(HERE/'records'/f'L{l}-{s}') for l,s in BOOKINGS]
    book = json.loads((HERE/'manifest.json').read_bytes())
    train = [r['groups']['all'] for r in rows[:4]]
    base = sum(t['plus'] for t in train)/sum(t['n'] for t in train)
    longest = max(rows[4:],key=lambda r:book[r['key']]['writes'])
    return dict(trials=rows,constant=base,longest=longest['key'],train=summary(rows[:4],base),
                held=summary(rows[4:],base),shorter=summary([r for r in rows[4:] if r!=longest],base))


if __name__=='__main__':
    report = run()
    HERE.joinpath('hands.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for k in ('train','held','shorter'):
        print(k,report[k]['all'])
