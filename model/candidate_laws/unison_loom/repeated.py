"""Compare legal choices on repeated seams without requiring a common clock."""
import json
import numpy as np

from . import reader
from .remote_trips import Visits, END, KEYS, HERE, toggle
from .remote_loops import support
from .loop_timing import mean
from .field_tag import predict
from .latency import packet
from .contact_cone import paths, bound


def option(book,h):
    """Can the changed allocation stay at its two homes until their next meeting?"""
    u,v,x,y,bit = book.raw[h]
    if (u+v)%2==0:
        return None
    t,i = divmod(h,book.M)
    a,b = book.pair[i]
    if not book.continuing(t,{a:y-x,b:x-y}):
        return None
    for p,delta in [(a,y-x),(b,x-y)]:
        k = h
        for _ in range(2):
            k = book.next[k][p]
            l,r,o,_,w = book.raw[k]
            if (l+r+delta+w)//2!=o+delta*int(book.pair[k%book.M][0]==p):
                return None
        if book.next[k][p]!=h+book.M:
            raise ValueError('appointment sequence')
    now,again = book.address(h),book.address(h+book.M)
    # Here sent indexes the lower numbered home's win, not the actual gain.
    return dict(launch=now,contact=again,moves=[now,again],path=[b,a,b],kind=1,sent=bool(bit))


def candidates(book):
    early = {}
    pairs = []
    end = min(END,book.T)
    for w in [*range(2,17),*range(18,end-12+1)]:
        for i,e in enumerate(book.edge):
            if (e in early if w<=16 else e not in early or w-early[e]['launch'][0]<13):
                continue
            row = option(book,(w-1)*book.M+i)
            if row is not None:
                if w<=16:
                    early[e] = row
                else:
                    pairs.append((early[e],row))
    return sorted(pairs,key=lambda p:(p[0]['launch'][0]-p[1]['launch'][0],p[1]['launch']))


def choose(book):
    used = set()
    found = []
    for a,b in candidates(book):
        e = a['launch'][1]
        if e in used:
            continue
        used.add(e)
        found.append((a,b))
        if len(found)==4:
            break
    return found


def addresses(pairs):
    return [[a['launch'][1],a['launch'][0],b['launch'][0]] for a,b in pairs]


def choices(book):
    pairs = choose(book)
    observed = sum(int(b['sent'])<<i for i,(_,b) in enumerate(pairs))
    valid = []
    for w in range(1<<len(pairs)):
        changed = [b for i,(_,b) in enumerate(pairs) if (w^observed)>>i&1]
        trial = toggle(book,changed)
        if trial is None:
            raise ValueError('overlap or stop')
        other = choose(trial)
        if addresses(other)!=addresses(pairs):
            continue
        if sum(int(b['sent'])<<i for i,(_,b) in enumerate(other))!=w:
            raise ValueError('alternative word')
        valid.append(w)
    return pairs,observed,valid


def receivers(info,book,B,pairs):
    # All comparisons refer to the same holder of a given loop.
    by_home = []
    delays = []
    for a,b in pairs:
        d,_ = support(B,[a],book.T)
        lag = paths(book,a['launch'][1])
        by_home.append([lag[x][-1][0] for x in range(book.n)])
        delays.append(d)
    dist = np.array(delays)
    lag = np.array(by_home)
    faces = np.asarray(info['faces'])
    local = np.zeros(len(dist.T),bool)
    out = []
    for c in range(len(dist.T)):
        holders = np.flatnonzero((faces==c).any(axis=1))
        gaps = dist[:,c,None]-lag[:,holders]
        k = gaps.min(axis=0)
        if holders[0]==0 and k[0]>=1 and dist[:,c].min()>=2:
            local[c] = True
        i = int(np.argmax(k))
        out.append(dict(corner=c,home=int(holders[i]),k=int(k[i]),all=int(k.min()),
                        d=int(dist[:,c].min()),individual=gaps[:,i].tolist()))
    def mask(name,min_cycles):
        return np.array([s['d']>=2 and s[name]>=min_cycles for s in out])
    main = mask('k',1)
    return out,dict(main=main,home_zero=local,every=mask('all',1),two=mask('k',2),
                    even=main&(np.arange(len(main))%2==0),odd=main&(np.arange(len(main))%2==1))


def trial(key):
    info,tape,_,j,_,_,_,B = packet(key)
    book = Visits(key)
    pairs,observed,valid = choices(book)
    stations,masks = receivers(info,book,B,pairs)
    start = max(b['contact'][0] for _,b in pairs)
    T = min(END,book.T)
    raw = tape['rate'][:T]
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    base = j[:T].copy()
    shifts = np.zeros((len(pairs),*base.shape))
    timing = []
    error = 0.
    field,gap = mean(info,z,base)
    error = max(error,gap)
    for i,(a,b) in enumerate(pairs):
        flipped = toggle(book,[a])
        if flipped is None:
            raise ValueError('illegal early proposal')
        first,later = a['launch'][0],b['launch'][0]
        edge = a['launch'][1]
        shifts[i,later-1:later+1,edge] = (1,-1)
        base -= shifts[i]*int(b['sent'])
        other = j[:T].copy()
        other[first-1:first+1,edge] += (1-2*int(a['sent']))*np.array([1,-1])
        alt,gap = mean(info,z,other)
        error = max(error,gap)
        _,early = support(B,[a],T)
        blind = np.arange(T)[:,None]<early
        if np.any(abs(field-alt)[blind]>1.e-11):
            raise ValueError('early choice leak')
        timing.append(dict(home=a['path'][1],other=a['path'][0],edge=edge,
                    first=first,later=later,gap=later-first,blind=int(blind.sum()),
                    bound=bound(later-first,1),two=bound(later-first,2)))
    d,f = support(B,[b for _,b in pairs],T)
    values = []
    quiet = None
    mesh = reader.layout(info)
    for w in valid:
        flux = base+shifts[(w>>np.arange(len(pairs))&1).astype(bool)].sum(axis=0)
        if np.array_equal(flux,j[:T])!=(w==observed):
            raise ValueError('bad word')
        predicted,gap = mean(info,z,flux)
        values.append(predicted)
        error = max(error,gap)
        control = predict(mesh,z,flux,force=False)[:,d>=2]
        if quiet is not None and not np.array_equal(control,quiet):
            raise ValueError('unforced remote dependence')
        quiet = control
    pred = np.stack(values)
    if np.any(np.ptp(pred[:,np.arange(T)[:,None]<f],axis=0)>1.e-11):
        raise ValueError('late choice leak')
    results = {}
    for label,mask in dict(**masks,before=masks['main']).items():
        use = mask&(np.arange(T)[:,None]<f if label=='before' else np.arange(T)[:,None]>=start)
        delta = pred[:,use]-pred[0,use]
        log = reader.S*np.sum(delta*(raw[use]-pred[0,use]-.5*delta),axis=(1,2))
        results[label] = dict(n=int(use.sum()),corners=int(mask.sum()),scores=log.tolist())
    return dict(times=timing,stations=stations,local=np.flatnonzero(masks['home_zero']).tolist(),
                valid=valid,truth=observed,discrepancy=error,
                tests=results,start=start+1,stop=T)


def rank(data,label):
    joint = np.array([0.])
    for run in data.values():
        s = np.array(run['tests'][label]['scores'])
        joint = (joint[:,None]+(s-s[run['valid'].index(run['truth'])])).ravel()
    total = len(joint)
    n = int(np.sum(joint>=-1.e-8))
    return dict(n=sum(x['tests'][label]['n'] for x in data.values()),
                rank=n,choices=total,p=n/total)


def run():
    runs = {}
    for k in KEYS:
        runs[k] = trial(k)
    return dict(runs=runs,total={label:rank(runs,label) for label in runs[KEYS[0]]['tests']})


if __name__=='__main__':
    result = run()
    (HERE/'repeated.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for k,r in result['runs'].items():
        print(k,r['truth'],np.argmax(r['tests']['main']['scores']),r['discrepancy'])
    print(result['total'])
