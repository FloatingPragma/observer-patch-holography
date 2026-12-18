"""A moving hand, a record of home zero, and a later causal comparison."""
import json
from math import acosh,log,pi

import numpy as np

from . import clock_fit as cf, return_clock, order_rate
from .latency import packet
from .remote_trips import HERE, KEYS, Visits

CAP = log(3)/pi
TIGHT = CAP*acosh(3)/2


def intervals(data,dist,T,loss):
    b = data['origin']
    j = data['write']
    i = j-data['age']
    outward,back = dist[0,b],dist[b,0]
    # P can be any integer between these endpoints. Both reports must be
    # incomparable in both directions, even allowing 'loss' extra writes.
    lo = np.maximum(1,j-outward+1+loss)
    hi = i+back-1-loss
    return (i>=1)&(lo<=hi)&(j+back<=T), (lo+hi)//2, j+back


def optimum(data,cap,mirror=False):
    # Maximum probability of the actual sign on the whole permitted arc.
    base = np.where(data['plus'],data['offset'],1-data['offset'])
    c = np.where(data['plus'],data['cross'],-data['cross'])
    phi = np.angle(c)%(2*pi)
    if mirror:
        phi = np.minimum(phi,2*pi-phi)
    value = np.maximum(c.real,(c*np.exp(-1j*cap)).real)
    if mirror:
        value = np.maximum(value,(c*np.exp(1j*cap)).real)
    return base+np.where(phi<=cap,abs(c),value)


def assess(data,theta,mirror=False,arc=CAP):
    p = cf.plus(data,theta*data['age'])
    ll = float(np.log(np.where(data['plus'],p,1-p)).sum())
    def score(cap):
        return ll-float(np.log(optimum(data,cap,mirror)).sum())-1.e-7
    m = score(arc)
    limit = None
    if m>=log(20):
        l,h = arc,2*pi
        for _ in range(44):
            z = (l+h)/2
            if score(z)>=log(20):
                l = z
            else:
                h = z
        limit = arc/l
    return dict(n=len(data),plus=int(data['plus'].sum()),homes_seen=len(set(data['origin'].tolist())),
                log_e=m,log10_bound=min(0.,-m/log(10)),upper=limit)


def run():
    man = json.loads((HERE/'manifest.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    cases = {}
    sets = {}
    for key in KEYS:
        info,*_ = packet(key)
        book = Visits(key)
        data = return_clock.read(key,theta)[0]
        local = cf.observations(key,man,independent=True,stop=52)
        local_mask = (data['write']==1)|data['stay']
        if not np.array_equal(local[['origin','write','end','age','plus']],
                              data[local_mask][['origin','write','end','age','plus']]):
            raise ValueError('clock subset')
        for name,mode in [('parents',False),('contacts',True)]:
            dist = order_rate.delays(info,book,mode)
            for loss in [0,1,2]:
                label = name+str(loss)
                mask,p,ret = intervals(data,dist,book.T,loss)
                take,_,_ = intervals(local,dist,book.T,loss)
                sets.setdefault(label,{})[key] = dict(all=data[mask],long=data[mask&(data['age']>=2)],
                            no_links=local[take],long_no_links=local[take&(local['age']>=2)])
                if label=='contacts2':
                    # An audit trail of origin and readout addresses independent of phase fits.
                    events = []
                    for h in np.flatnonzero(mask):
                        x = data[h]
                        events.append([int(z) for z in [x['origin'],x['write']-x['age'],x['write'],
                                x['end'],p[h],ret[h],x['stay'],x['plus']]])
                    cases[key] = events
    tests = {}
    for label,panel in sets.items():
        results = {}
        for name in panel[KEYS[0]]:
            samples = [panel[k][name] for k in KEYS]
            d = np.concatenate(samples)
            results[name] = dict(all=assess(d,theta),both_signs=assess(d,theta,True),
                omit_longest=assess(np.concatenate(samples[1:]),theta),
                tighter=assess(d,theta,arc=TIGHT),tighter_mirror=assess(d,theta,True,TIGHT),
                tighter_separate={k:assess(row,theta,arc=TIGHT) for k,row in zip(KEYS,samples,strict=True)},
                separate={k:assess(row,theta) for k,row in zip(KEYS,samples,strict=True)})
        tests[label] = results
    return dict(cap=CAP,tighter=TIGHT,reference=theta,tests=tests,contacts2=cases)


if __name__=='__main__':
    doc = run()
    (HERE/'moving_hand.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for label,x in doc['tests'].items():
        print(label,[(k,y['all']['n'],round(y['all']['log_e'],2),round(y['both_signs']['log_e'],2),
                      round(y['omit_longest']['log_e'],2)) for k,y in x.items()])
