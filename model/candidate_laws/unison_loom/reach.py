"""Measure how much conformal reach a late, randomized transfer history requires."""
import json
import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..chime import ports
from . import connection as cn, reader
from .field_tag import predict
from .latency import packet
from .later import verified, changes, alternative
from .law import HERE, BOOKINGS

END = 44


def reach(gamma,earliest,duration):
    if gamma==0:
        return duration
    return np.exp(-gamma*earliest)*(-np.expm1(-gamma*duration))/gamma


def masks(B,rows,speed,matched):
    C = (B!=0).astype(int)
    dist = shortest_path((C.T@C)>0,directed=False,unweighted=True).astype(int)
    times = np.arange(END)[:,None]
    d = np.array([dist[C[e].astype(bool)].min(axis=0) for _,e,_ in rows])
    far = d.min(axis=0)
    yield 'remote',np.broadcast_to(far>0,(END,len(far)))
    yield 'distant',np.broadcast_to(far>1,(END,len(far)))
    rates = {str(g):np.log(g)/24 for g in [1,1.25,2,4]}
    rates['matched'] = matched
    for label,gamma in rates.items():
        for control in [0,1]:
            allowed = np.broadcast_to(far>0,(END,len(far))).copy()
            for (t,_,_),sep in zip(rows,d,strict=True):
                start = t-control
                flight = np.maximum(0,times-start)
                radius = speed*reach(gamma,start,flight)
                allowed &= (times<start)|(np.sqrt(3)*sep/2>radius+control+1.e-12)
            yield label+('_wide' if control else '_point'),allowed


def independent(info,z,j):
    mesh = cn.Mesh(info)
    port = reader.layout(info).port
    a = np.expm1(1j*z)[:,None,None]
    U = np.eye(5)+a*ports.P[port]+a.conj()*ports.Q[port]
    E = np.zeros_like(U)
    out = []
    for gain in j:
        face,grad = mesh.evaluate(U)
        out.append(cn.channels(face))
        U,E = mesh.step(U,E,gain,grad)
    return np.array(out)


def trial(key,speed,matched):
    info,tape,_,j,_,_,_,B = packet(key)
    rows = [r for r in verified(info,tape)[1] if 8<=r[0]+1<=22]
    if len(j)<END:
        raise ValueError('incomplete window')
    base,truth,labels = changes(j[:END],rows)
    mesh = reader.layout(info)
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    means = np.stack([predict(mesh,z,alternative(base,rows,label)) for label in labels])
    second = independent(info,z,j[:END])
    raw = tape['rate'][:END]
    result = dict(truth=truth,launches=len(rows),first=min(t for t,e,b in rows)+1,
                  drift=float(np.max(abs(means[truth]-second))),
                  chi2=float(reader.S*((raw-means[truth])**2).sum()),n=raw.size,tests={})
    ref = means[0]
    for name,select in masks(B,rows,speed,matched):
        diff = means[:,select]-ref[select]
        residual = (raw-ref)[select]
        score = reader.S*np.sum(diff*(residual-.5*diff),axis=(1,2))
        spread = reader.S/2*np.sum((diff-diff.mean(axis=0))**2)/len(diff)
        result['tests'][name] = dict(scores=score.tolist(),spread=float(spread),
            reports=int(select.sum()),changed=int(np.any(abs(diff)>1.e-12,axis=(0,2)).sum()))
    return result


def rank(records):
    table = {}
    for test in records[0]['tests']:
        grid = np.array([0.])
        value = 0.
        spread = 0.
        hits = 0
        for r in records:
            case = r['tests'][test]
            a = np.array(case['scores'])
            grid = (grid[:,None]+a).ravel()
            value += a[r['truth']]
            spread += case['spread']
            hits += int(a[r['truth']]-np.max(np.delete(a,r['truth']))>1.e-8)
        tail = int(np.sum(grid>=value-1.e-8))
        table[test] = dict(p=tail/len(grid),tail=tail,total=len(grid),spread=spread,wins=hits)
    return table


def run():
    f = json.loads((HERE/'facets.json').read_bytes())['5']['groups']['L2']
    speed = float(np.sqrt(f['speed2'])*reader.H*4)
    m = json.loads((HERE/'modular_clock.json').read_bytes())['L1']
    matched = m['best']['log_delay_scale']
    data = {f'L2-{s}':trial(f'L2-{s}',speed,matched) for l,s in BOOKINGS if l==2}
    return dict(speed=speed,matched=matched,earliest=8,
                fraction=float(np.exp(-7*matched)),
                lower_rate_fraction=float(np.exp(-7*m['outer'][0][0]['log_delay_scale'])),
                results=data,all=rank(list(data.values())),
                shorter=rank([r for k,r in data.items() if k!='L2-6093']))


if __name__=='__main__':
    data = run()
    (HERE/'reach.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(data['speed'],data['matched'],data['fraction'],data['lower_rate_fraction'])
    for k,r in data['results'].items():
        print(k,r['truth'],r['first'],r['drift'],r['chi2'],r['n'])
    for k,v in data['all'].items():
        print(k,v['wins'],v['tail'],round(v['spread'],4),data['shorter'][k]['tail'])
