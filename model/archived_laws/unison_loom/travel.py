"""Ages of the measured hands when the scheduled appointments are timed events."""
import json
from math import log, pi
import numpy as np

from . import cutoff_events as ev, clock_fit as cf, return_clock
from .phase_records import read
from .cutoff_paths import HERE, KEYS, archive

CHARTS = {'steady': (1.,1.), 'growing': (.999,1.), 'contracting': (1.001,.84)}
RATE = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']


def locations(key):
    return np.array(json.loads((HERE/'cutoff_events.json').read_bytes())[key]['sites'],dtype=np.int64)


def prep(key):
    y,D,_ = archive(key)
    data,err = return_clock.read(key,RATE)
    if max(err)>1.e-7 or not np.array_equal(data['plus'],y[data['write']-1,data['end']]>0):
        raise ValueError('analyser or signs')
    d = read(key)
    n = d.mesh.n
    # Arrows indexed by departure slot then home.
    arrows = ev.edges(d)['hands']
    current = np.arange(n)
    tally = [[] for _ in range(n)]
    legs, signs, counts = [], [], []
    for t in range(len(y)):
        cursor = np.zeros(n,int)
        source = current.copy()
        # Identify a transfer by replaying the measured amounts.
        stock = d.stock[t].copy()
        switches = np.zeros(n,int)
        for ids in d.mesh.visits:
            i,j = d.mesh.pair[ids].T
            tag = (d.gains[t,ids]!=0)&((stock[i]+stock[j])%2==1)
            for h in np.r_[i,j]:
                u = cursor[h]*n+h
                if h not in d.mesh.pair[arrows[u,1]-n]:
                    raise ValueError('appointment order')
                tally[source[h]].append(t*len(arrows)+int(u))
                cursor[h] += 1
            left,right = i[tag],j[tag]
            if not np.all(y[t,left]) or not np.all(y[t,right]):
                raise ValueError('unread crossing')
            switches[source[left]] += 1
            switches[source[right]] += 1
            source[left],source[right] = source[right],source[left]
            stock[i] += d.gains[t,ids].astype(int)
            stock[j] -= d.gains[t,ids].astype(int)
        if not np.all(cursor==3):
            raise ValueError('bad cursor')
        for i,h in enumerate(source):
            tally[h].append(t*len(arrows)+3*n+i)
            if y[t,i]:
                route = tally[h]
                legs.append(route)
                signs.append([h,i,t+1,route[0]//len(arrows),int(y[t,i])])
                counts.append(int(switches[h]))
                tally[h] = []
            elif h!=i:
                raise ValueError('lost hand')
    entries = np.array(signs)
    seen = entries[:len(data)]
    if not (np.array_equal(seen[:,:3],np.array([data['origin'],data['end'],data['write']]).T)
            and np.array_equal(seen[:,2]-seen[:,3],data['age'])
            and np.array_equal(data['stay'],np.array(counts[:len(data)])==0)):
        raise ValueError('different routes')
    return d,arrows,legs,entries,np.array(counts),data


def durations(points,arrows,T,q,first):
    """Comoving period one. U is the free-fall proper-time upper bound per leg."""
    i,j,k = arrows.T
    tick = first*q**np.arange(T)[:,None]
    a = points[i,3]
    b = points[j,3]+tick*k
    dx = points[j,:3]-points[i,:3]
    dist2 = np.sum(dx*dx,axis=1)
    if not np.all(b-a>np.sqrt(dist2)):
        raise ValueError('nontimelike')
    interval = np.sqrt((b-a)**2-dist2)
    if q==1:
        return interval/first
    r = 1-q
    z = abs(r)*interval/(2*np.sqrt((tick-r*a)*(tick-r*b)))
    return 2*np.arcsinh(z)/abs(log(q))


def sum_legs(u,legs):
    size = np.array(list(map(len,legs)))
    return np.add.reduceat(u.ravel()[np.concatenate(legs)],np.cumsum(size)-size)


def free(d,age,slack=1.e-7):
    # Upper bound throughout each interval. Split only competitive intervals.
    b = np.where(d['plus'],d['offset'],1.-d['offset'])+slack
    c = np.where(d['plus'],d['cross'],-d['cross'])
    ref = cf.score(d,RATE)
    step = pi/128
    grid = (2*np.arange(128)+1)*step
    best,theta = -np.inf,None
    upper = -np.inf
    for _ in range(18):
        z = c*np.exp(-1j*np.outer(grid,age))
        p = b+z.real
        if np.any(p<=0):
            raise ValueError('nonpositive forecast')
        ll = np.log(p).sum(axis=1)
        ub = ll+abs((z.imag*age/p).sum(1))*step+((abs(c)*(step*age)**2/2)/p).sum(1)
        k = int(ll.argmax())
        if ll[k]>best:
            best,theta = ll[k],float(grid[k])
        active = ub>=best
        upper = float(max(best,ub.max()))
        if upper-best<1.e-6:
            break
        step /= 2
        centre = grid[active]
        grid = np.r_[centre-step,centre+step]
    return dict(theta=theta,lower=float(ref-upper-1.e-7),width=float(upper-best))


def score(d,age):
    phi = RATE*age
    b = np.where(d['plus'],d['offset'],1.-d['offset'])
    c = np.where(d['plus'],d['cross'],-d['cross'])
    peak = np.maximum(c.real,(c*np.exp(-1j*phi)).real)
    any_path = np.where(np.angle(c)%(2*pi)<=phi,abs(c),peak)
    ref = cf.score(d,RATE)
    fixed = float(ref-np.log(b+(c*np.exp(-1j*phi)).real).sum())
    slow = float(ref-np.log(b+any_path+1.e-7).sum())
    return dict(n=len(d),fixed=fixed,shorter=slow,free=free(d,age),
                ratio=np.quantile(age/d['age'],[0,.25,.5,.75,1]).tolist())


def run(charts=None):
    series,details,all_times = [],{},[]
    for key in KEYS:
        d,arrows,legs,signs,swaps,data = prep(key)
        series.append(data)
        p = (locations(key) if charts is None else charts[key])/ev.UNIT
        times = np.array([sum_legs(durations(p,arrows,len(d.stock),q,b),legs)
                          for q,b in CHARTS.values()]).T
        all_times.append(times[:len(data)])
        details[key] = dict(rows=[[*s,int(m),*t.tolist()]
                                for s,m,t in zip(signs.tolist(),swaps,times)],used=len(data))
        print(key,len(signs),len(data),np.round(times[:len(data)].sum(0),3),flush=True)
    labels = np.concatenate([np.repeat(i,len(d)) for i,d in enumerate(series)])
    d = np.concatenate(series)
    times = np.concatenate(all_times)
    cuts = dict(all=np.ones(len(d),bool),short=d['write']<=24,zero=d['origin']==0,
                stay=d['stay'],raw=d['stay']|(d['write']==1),omit=labels!=0)
    results = {}
    for i,name in enumerate(CHARTS):
        results[name] = {}
        for tag,mask in cuts.items():
            v = score(d[mask],times[mask,i])
            results[name][tag] = v
            print(name,tag,v['n'],np.round([v['fixed'],v['shorter'],v['free']['lower'],v['free']['theta']],4),flush=True)
    return dict(theta=RATE,histories=details,scores=results)


if __name__=='__main__':
    result = run()
    (HERE/'travel.json').write_text(json.dumps(result,separators=(',',':'),allow_nan=False)
                                  .replace('],[','],\n[')+'\n')
