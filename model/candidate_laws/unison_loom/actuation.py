"""Local phase actuations, electric timing comparisons and two distant responses."""
import json
import numpy as np
from scipy.special import ndtr

from . import reader, reach, shutter
from .contact_cone import bound
from .field_tag import predict
from .latency import packet
from .phase_witness import strict,late_change
from .remote_trips import HERE, Visits
from .remote_loops import components,fit


def rotate(x,n):
    pair = x[...,::2]+1j*x[...,1::2]
    rotor = np.exp(1j*np.asarray(n)[...,None]*np.array([1/9,-1/6]))
    y = pair*rotor
    return np.stack((y.real,y.imag),axis=-1).reshape(x.shape)


def targets(panel):
    chosen = {}
    for r in panel['rows']:
        for c in r['cases']:
            index = c['write'],c['corner']
            if index not in chosen or (-abs(c['delta']),c['edge'])<(-abs(chosen[index]['delta']),chosen[index]['edge']):
                chosen[index] = c
    return list(chosen.values())


def alignment(c,o,z,j,B,guide,choices):
    # t is the report after a local change. Use the opening meter for the
    # independent test if closing data choose the projection.
    loop = (2*guide[:,:,1]-3*guide[:,:,3])/5
    selected = np.zeros_like(loop,dtype=bool)
    for q in choices:
        selected[q['write'],q['corner']] = True
    use = (selected.astype(int)@(B!=0).T)>0
    old = lambda x:np.roll(x,1,axis=0)
    current = c-old(c)-j
    response = -reader.H*loop@B.T
    out = {}
    for label,w0 in [('measured',current),('calibrated',response)]:
        meter = np.roll(o,-1,axis=0) if label=='measured' else (np.roll(o,-1,axis=0)+c)/2
        var = 3 if label=='measured' else 1.5
        x = meter-old(meter)-j
        for lag in [-1,0,1]:
            # Proposal: z[t+lag] measures the signal driving the increment at t.
            w = (w0-np.roll(w0,-lag or -1,axis=0))*use
            v = reader.H*w@B
            obs = float((w*x).sum()+(v*np.roll(z,-lag,axis=0)).sum())
            variance = var*np.sum((w-np.roll(w,-1,axis=0))**2)+(39/25)*np.sum(v**2)
            out[label+'_'+str(lag)] = [obs,float(variance)]
    return out


def local(key,panel):
    info,tape,_,j,o,c,z,B = packet(key)
    use = targets(panel)
    w = np.array([q['write'] for q in use])
    g = np.array([q['corner'] for q in use])
    n = np.array([q['delta'] for q in use])
    stop = max(w)+3
    first = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    pred = predict(reader.layout(info),first,j[:stop])
    shift = rotate(pred[w,g],n)
    if np.min(np.linalg.norm(shift-pred[w,g],axis=1))<=1.e-9:
        raise ValueError('local actuation absent')
    assignments = {}
    results = {}
    for label,block in [('both',slice(None)),('triplet',slice(2)),('doublet',slice(2,4))]:
        results[label] = components(pred[w,g,block],shift[:,block],tape['rate'][w,g,block])
    results['prior'] = components(pred[w-1,g],rotate(pred[w-1,g],n),tape['rate'][w-1,g])
    # Each actuator can occur in more than one loop. Count only one electric value per seam.
    for q in use:
        t,e = q['write']-1,q['edge']
        assignments[t,e] = 1-2*int(tape['lo'][t,e]>tape['hi'][t,e])
    t,e = np.array(list(assignments)).T
    loop = (2*pred[:,:,1]-3*pred[:,:,3])/5
    p = np.cumsum(j[:stop]-reader.H*loop@B.T,axis=0)[t,e]
    for name,data in [('closing',c[t,e]),('following',o[t+1,e])]:
        results[name] = components(p,p+np.array(list(assignments.values())),data)
    times = alignment(c[:stop],o[:stop],z[:stop],j[:stop],B,pred,use)
    return dict(reports=len(w),meters=len(t),parts=results,times=times)


def distant(key,row,case):
    info,tape,_,j,o,c,z,B = packet(key)
    n = len(j)
    book = Visits(key)
    s,t,e = row['first'],row['late'],row['seam']
    w,g,f = case['write'],case['corner'],case['edge']
    corner = int(np.flatnonzero(B[e])[0])
    site = row['source']
    assert corner in info['faces'][site]
    options = [j]+[late_change(j,u,e,tape['lo'][u-1,e]>tape['hi'][u-1,e]) for u in [s,t]]
    first = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    mesh = reader.layout(info)
    y = np.stack([predict(mesh,first,x) for x in options])
    check = np.stack([reach.independent(info,first,x) for x in options])
    err = np.max(abs(y-check),axis=(0,2,3))
    stop = int(np.flatnonzero(np.r_[err>=1.e-5,True])[0])
    if stop<60:
        raise ValueError('short calibrated prefix')
    if np.max(abs(y[0,:w+1,g]-y[1,:w+1,g]))>1.e-11:
        raise ValueError('not blind')
    start = t+case['d']+1
    def stats(k):
        y0,y1 = y[0,:k,g],y[2,:k,g]
        v = components(y0,y1,tape['rate'][:k,g])
        return dict(through=k,accuracy=float(ndtr(np.sqrt(v['energy'])/2)),
                    log_gain=v['response']-v['energy']/2,**v)
    local = rotate(y[0,w,g],case['delta'])
    def event(u,i,a,b):
        return dict(write=u+1,corner=i,measured=tape['rate'][u,i].tolist(),
                    forecast=a.tolist(),other=b.tolist(),norm=float(np.linalg.norm(a-b)))
    visits = shutter.paths(book,e)
    peers = book.pair[book.edge.index(f)]
    clocks = json.loads((HERE/'repeated_clock.json').read_bytes())['stationary']
    return dict(source=site,seam=e,receiver=min(peers),control=f,chains=[visits[x] for x in peers],
                choices=[book.raw[(u-1)*book.M+book.edge.index(m)] for u,m in [(s,e),(w,f),(t,e)]],
                source_report=event(s,corner,y[0,s,corner],y[1,s,corner]),
                actuator_report=event(w,g,y[0,w,g],local),
                distant_report=event(start-1,g,y[0,start-1,g],y[2,start-1,g]),
                hands=clocks['panels'][key]['homes'][str(site)],precision=float(max(err[:stop])),
                bound=bound(t-s-3,case['opening']-2),windows=[stats(i) for i in (start,60,stop)])


def run():
    data = json.loads((HERE/'shutter.json').read_bytes())
    cases = {k:local(k,p) for k,p in data.items()}
    x = next(iter(cases.values()))
    fits = {label:fit([c['parts'][label] for c in cases.values()]) for label in x['parts']}
    scores = {}
    for label in x['times']:
        v,d = np.sum([c['times'][label] for c in cases.values()],axis=0)
        scores[label] = float(v/np.sqrt(d))
    return dict(runs=cases,local=fits,timing=scores,examples={k:distant(k,r,c) for k,r,c in strict(data)})


if __name__=='__main__':
    doc = run()
    (HERE/'actuation.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print({k:(v['gain'],v['sd']) for k,v in doc['local'].items()})
    print(doc['timing'])
    for k,v in doc['examples'].items():
        print(k,v['bound'],v['distant_report']['norm'],[(x['through'],x['accuracy'],x['log_gain']) for x in v['windows']])
