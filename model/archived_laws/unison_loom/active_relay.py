"""Do later choices influence the same detector during active repair, allowing relays?"""
import json
import numpy as np
from scipy.special import ndtr

from .contact_cone import bound
from .phase_witness import central, UNIT, BITS
from .remote_trips import HERE, Visits, END
from .latency import packet
from .loop_timing import mean
from . import delivery_rate as rate, return_clock


def flip(book,j,t,e):
    # No counterfactual readings. Hold all other contrast signs fixed.
    x = np.array(book.ends[t-2])
    alt = j.copy()
    for u in range(t-1,len(j)):
        for i,(a,b) in enumerate(book.pair):
            edge = book.edge[i]
            coin = book.raw[u*book.M+i][-1]^(u==t-1 and e==edge)
            v = x[a]+x[b]
            left = (v+coin)//2
            alt[u,edge] = left-x[a]
            x[a],x[b] = left,v-left
        if u+1<len(j) and not (0 in x and 2 in x):
            return None
    return alt


def choose(book,j,r,site):
    for t in range(len(j)-12,max(r['w']+1,r['s']+12),-1):
        for e in sorted(book.edge[i] for i,p in enumerate(book.pair)
                        if (r['source'] in p if site else r['seam']==book.edge[i])):
            u,v = book.raw[(t-1)*book.M+book.edge.index(e)][:2]
            if (u+v)%2!=1:
                continue
            alt = flip(book,j,t,e)
            if alt is not None:
                return t,e,alt
    return None


def witness(B,j,alt,baseline,g):
    n = 0
    for k,(a,b) in enumerate(zip(baseline,central(B,alt[:-1]),strict=True)):
        diff = b[0][g]-a[0][g]
        radius = b[1]+a[1]
        if radius<abs(diff)<UNIT-radius:
            if k<np.flatnonzero((j!=alt).any(axis=1))[0]+1:
                raise ArithmeticError('premature')
            return dict(label=k+1,mid=str(diff),radius=str(radius),bits=BITS)
        n += 1
    raise ArithmeticError(f'unresolved comparison through {n}')


def run():
    records = json.loads((HERE/'final_bit.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    panels = {}
    for site in (False,True):
        panels[site] = dict(records=[],missed=[])
    for key,entry in records.items():
        info,tape,_,j,_,_,_,B = packet(key)
        j = j[:END]
        book = Visits(key)
        baseline = list(central(B,j[:-1]))
        z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
        means,err = mean(info,z,j)
        for r in entry['cases']:
            results = {}
            for site in panels:
                selection = choose(book,j,r,site)
                if selection is None:
                    panels[site]['missed'].append([key,r['source']])
                    continue
                t,e,alt = selection
                g = r['loop']
                if (t,e) not in results:
                    cert = witness(B,j,alt,baseline,g)
                    other,prec = mean(info,z,alt)
                    diff = means[:,g]-other[:,g]
                    v = float((diff**2).sum()/3)
                    log_gain = float(np.sum((tape['rate'][:len(j),g]-other[:,g])*diff)/3-v/2)
                    gap = t-r['s']-3
                    results[t,e] = dict(key=key,home=r['source'],s=r['s'],listener=r['listener'],
                        loop=g,later=t,seam=e,gap=gap,limit=bound(gap,1),certificate=cert,
                        through=len(j),changed=int((j!=alt).sum()),error=max(err,prec),
                        v=v,log_gain=log_gain,accuracy=float(ndtr(np.sqrt(v)/2)))
                panels[site]['records'].append(results[t,e])
    readings = {key:return_clock.read(key,theta)[0] for key in records}
    for x in panels.values():
        for name in ['stationary','within']:
            pool = []
            n = 0
            for r in x['records']:
                data = readings[r['key']]
                keep = data['origin']==r['home']
                if name=='within':
                    keep &= ((data['write']-data['age']>=r['s']+2)&(data['write']<=r['later']-1))
                n += int(keep.sum())
                pool.append((rate.curve(data[keep],theta),r['limit']*np.log(3)/(2*np.pi)))
            x[name] = dict(n=n,**rate.joint(pool))
    return dict(seam=panels[False],home=panels[True])


if __name__=='__main__':
    output = run()
    (HERE/'active_relay.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    for k,p in output.items():
        print(k,len(p['records']),p['stationary'],p['within'])
        print([(r['home'],r['later'],r['certificate']['label'],round(r['accuracy'],4)) for r in p['records']])
