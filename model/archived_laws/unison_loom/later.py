"""Later randomized outward and compensating transfers in the unchanged Loom journals."""
import json
import numpy as np

from ..chime import sphere
from ..unison_weave.continuity import endpoints
from . import reader
from .latency import packet
from .law import HERE, BOOKINGS


def candidates(mesh,loads):
    """Fixed induced matching using only the loads before this two-write block."""
    a,b = mesh.pair.T
    preferred = (loads[a]+loads[b])%2
    priority = np.lexsort((np.arange(len(a)),mesh.slot.sum(axis=1),-preferred))
    near = [set([i]) for i in range(mesh.n)]
    for x,y in mesh.pair:
        near[x].add(y)
        near[y].add(x)
    occupied = set()
    for e in priority:
        x,y = a[e],b[e]
        if x not in occupied and y not in occupied:
            yield int(e)
            occupied.update(near[x]|near[y])


def splits(info,tape):
    """Yield each tested choice when both visits are available."""
    mesh = reader.layout(info)
    codes = sphere._codes(info).reshape(mesh.n,-1,3).transpose(1,0,2).astype(int)
    col,side = endpoints(info)
    coin = (tape['lo']>tape['hi']).astype(int)
    for t in range(1,len(codes)-1,2):
        for e in candidates(mesh,codes[t,:,0]//27):
            a,b = mesh.pair[e]
            i,k = mesh.slot[e]
            origin = codes[t,a,i]
            if (origin//27+origin//9%3)%2!=1:
                continue
            ok = True
            bit = int(coin[t,e])
            if origin//3%3-origin%3!=2*bit-1:
                raise ValueError('initial allocation')
            for x,s,d in [(a,i,1-2*bit),(b,k,2*bit-1)]:
                # Change only the unit held at x on the way to the next comparison.
                for j in [1,2]:
                    r,p = t+(s+j)//3,(s+j)%3
                    edge = col[x,p]
                    code = codes[r,x,p]
                    u,v = code//27,code//9%3
                    winner = coin[r,edge] if side[x,p]>0 else 1-coin[r,edge]
                    alt = u+v+d
                    if not 0<=u+d<=2 or alt//2+(alt%2)*winner!=code//3%3+d:
                        ok = False
            yield t,e,bit,ok


def marked(info,tape):
    changed,accepted = 0,[]
    for t,e,bit,ok in splits(info,tape):
        changed += 1
        if ok:
            accepted.append([t,e,bit])
    return changed,accepted


def verified(info,tape):
    """All allowed word changes must leave admission and later transfers fixed."""
    mesh = reader.layout(info)
    codes = sphere._codes(info).reshape(mesh.n,-1,3).transpose(1,0,2).astype(int)
    n,rows = marked(info,tape)
    # Test the worst remaining vacancy and double count over all flips.
    for t in set(t for t,_,_ in rows):
        after = codes[t,:,-1]//3%3
        for value in [0,2]:
            bound = np.sum(after==value)
            for u,e,bit in rows:
                if u!=t:
                    continue
                old = after[mesh.pair[e]]
                alt = old+(1-2*bit)*np.array([1,-1])
                bound += min(0,np.sum(alt==value)-np.sum(old==value))
            if bound<1:
                raise ValueError('availability changes')
    return n,rows


def changes(j,rows):
    """Orbit representative from the invariant transfer ledger, separated from the answer."""
    tt,ee,bits = np.array(rows).T
    if len(rows)<3:
        raise ValueError('need three groups')
    truth = int(bits[:3]@(1<<np.arange(3)))
    group = np.arange(len(bits))%3
    labels = ((np.arange(8)[:,None]>>group)&1)^bits^bits[group]
    base = j.copy()
    base[tt,ee] -= bits
    base[tt+1,ee] += bits
    return base,truth,labels


def alternative(base,rows,label):
    t,e = np.array(rows)[:,:2].T
    flux = base.copy()
    flux[t,e] += label
    flux[t+1,e] -= label
    return flux


def wave(info,tape,B,j,rows):
    from scipy.sparse.csgraph import shortest_path
    from .field_tag import predict
    C = (B!=0).astype(int)
    mesh = reader.layout(info)
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    base,truth,labels = changes(j[:24],rows)
    if not np.array_equal(alternative(base,rows,labels[truth]),j[:24]):
        raise ValueError('incorrect branch')
    dist = shortest_path((C.T@C)>0,directed=False,unweighted=True).astype(int)
    when = np.full(mesh.corners,100)
    incident = np.zeros(mesh.corners,bool)
    hits = np.zeros((24,mesh.corners),bool)
    for t,e,b in rows:
        arm = C[e].astype(bool)
        incident |= arm
        hits[t+1,arm] = True
        when = np.minimum(when,t+1+dist[arm].min(axis=0))
    lag = np.arange(24)[:,None]-when
    events = {'incident':hits,'remote_front':(~incident)&(lag==0),
              'remote':(~incident)&(lag>=0),'remote_late':(~incident)&(lag>=3)}
    forecast = []
    for label in labels:
        trial = alternative(base,rows,label)
        forecast.append(predict(mesh,z,trial))
    forecast = np.stack(forecast)
    if np.any(forecast[:,lag<0]!=forecast[0,lag<0]):
        raise ValueError('early label dependence')
    off = [predict(mesh,z,alternative(base,rows,labels[w]),force=False)
           for w in [truth,truth^7]]
    if np.any(off[0][:,~incident]!=off[1][:,~incident]):
        raise ValueError('remote leak')
    measured = tape['rate'][:24]
    stats = {}
    for k,mask in events.items():
        ref = forecast[:,mask]
        score = -reader.S/2*np.sum((ref-measured[mask])**2,axis=(1,2))
        spread = reader.S/2*np.mean(np.sum((ref-ref[truth])**2,axis=(1,2)))
        stats[k] = dict(scores=(score-score[0]).tolist(),divergence=float(spread),
                        events=int(mask.sum()),winner=int(score.argmax()))
    return dict(truth=truth,launches=len(rows),outside=int((~incident).sum()),
                earliest_check=int((lag<0).sum()),statistics=stats)


def audit(key):
    info,tape,_,j,o,c,z,B = packet(key)
    mesh = reader.layout(info)
    n,rows = verified(info,tape)
    data = []
    for t,e,bit in rows:
        v = [float(x) for x in (o[t,e],c[t,e],o[t+1,e])]
        data.append(dict(write=t+1,edge=e,homes=mesh.pair[e].tolist(),bit=bit,
                         transferred=int(j[t,e]),next_transfer=int(j[t+1,e]),detectors=v))
    result = dict(odd=n,accepted=len(rows),events=data)
    if info['level']==2:
        result['waves'] = {str(start):wave(info,tape,B,j,[r for r in rows if start<=r[0]+1<=22])
                           for start in [2,8]}
    return result


def sign_test(rows):
    from scipy.stats import binom
    x = np.array([p['detectors'] for r in rows for p in r['events']])
    signs = np.array([2*p['bit']-1 for r in rows for p in r['events']])
    o,c,f = x.T
    table = {}
    for name,v in [('closing',c-o),('opening',f-o),('paired',(c+f)/2-o),
                   ('before',o),('difference',c-f)]:
        if (v==0).any():
            raise ValueError('unresolved sign')
        k = int((v*signs>0).sum())
        table[name] = dict(hit=k,n=len(x),p=float(binom.sf(k-1,len(x),.5)))
    return table


def run():
    records = {f'L{l}-{s}':audit(f'L{l}-{s}') for l,s in BOOKINGS}
    results = {}
    for name in ['L1','L2','shorter']:
        rows = [r for key,r in records.items() if key.startswith(name)
                or (name=='shorter' and key.startswith('L2') and key!='L2-6093')]
        results[name] = dict(local=sign_test(rows))
        if name=='L1':
            continue
        for start in ['2','8']:
            waves = [r['waves'][start] for r in rows]
            panel = results[name][start] = {}
            for k in waves[0]['statistics']:
                total = np.array([0.])
                observed = 0.
                for w in waves:
                    v = np.array(w['statistics'][k]['scores'])
                    total = (total[:,None]+v).ravel()
                    observed += v[w['truth']]
                tail = int(np.sum(total>=observed-1.e-8))
                panel[k] = dict(p=tail/len(total),tail=tail,total=len(total),
                                divergence=sum(w['statistics'][k]['divergence'] for w in waves))
    return dict(receivers=records,scores=results)


if __name__=='__main__':
    report = run()
    (HERE/'later.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for name in ['L2','shorter']:
        print(name,report['scores'][name])
