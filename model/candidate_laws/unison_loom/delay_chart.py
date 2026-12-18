"""Infer a delay chart from timing tables. No source indices enter the chart fit."""
from itertools import combinations
import json

import numpy as np

from .delay_readings import HERE, KEYS, WINDOW
from .latency import packet
from .surface import chart


def table(records,name,stat='observed',level=2):
    raw,truth,ends = [],[],[]
    for k in KEYS:
        if k[1]!=str(level):
            continue
        run = records[k]
        for q in run['questions']:
            raw.append([r[stat] for r in q[name]])
            truth.append(2*q['truth']-1)
            ends.append(run['writes'])
    votes = np.array(raw)
    time = np.where(votes!=0,np.abs(votes),np.array(ends)[:,None]+1)
    signed = votes*np.array(truth)[:,None]
    return time.astype(float),dict(n=int(votes.size),miss=int((votes==0).sum()),
        wrong=None if stat in ('template','noise') else int((signed<0).sum()))


def centre(y):
    z = y-y.mean(axis=1,keepdims=True)
    return z-z.mean(axis=0,keepdims=True)


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def modes(y):
    return 2*np.linalg.svd(centre(y),full_matrices=False)[2].T


def study(y):
    s = np.linalg.svd(centre(y),compute_uv=False)
    return dict(singular=s.tolist(),
                lower_rms=[float(np.linalg.norm(s[k:])/np.sqrt(y.size)) for k in range(6)])


def design(v):
    return np.column_stack((np.ones(len(v)),-v))


def subset(v,n):
    a = design(v)
    ids = np.array(list(combinations(range(len(v)),n)))
    q = a[ids]
    det = np.linalg.det(q.transpose(0,2,1)@q)
    return ids[np.round(det,8).argmax()]


def reconstruct(basis,times,train,offset):
    """Only selected columns may reach this routine."""
    a = design(basis)
    if times.shape[1]!=len(train):
        raise ValueError('pass only exposed times')
    x = (times-offset[train])@np.linalg.pinv(a[train]).T
    return x,x@a.T+offset


def evaluation(basis,y,ids,offset):
    ids = np.asarray(ids)
    test = np.setdiff1d(np.arange(len(basis)),ids)
    x,pred = reconstruct(basis,y[:,ids],ids,offset)
    err = pred[:,test]-y[:,test]
    return dict(rms=rms(err),clipped=rms(np.clip(pred[:,test],1,WINDOW+1)-y[:,test]),
                absolute=float(np.mean(np.abs(err))),within5=int((abs(err)<=5).sum()),n=err.size,
                floor=study(y[:,test])['lower_rms'][2])


def compare(v,y,ids,offset):
    return [evaluation(v[:,:k],y,ids,offset) for k in range(4)]


def geometry():
    return chart(packet(KEYS[4])[0]['faces']).xyz[:12]


def angle_check(xyz,basis):
    """After fitting, align by a single orthogonal change of coordinates."""
    u,_,vh = np.linalg.svd(basis.T@xyz)
    placed = basis@u@vh
    r = np.linalg.norm(placed,axis=1)
    angles = np.degrees(np.arccos(np.clip(np.sum(placed*xyz,axis=1)/r,-1,1)))
    return dict(mean_error=float(angles.mean()),max_error=float(angles.max()),
                lengths=r.tolist(),directions=(placed/r[:,None]).tolist())


def training(train,hold,other):
    v = modes(train)[:,:3]
    offset = centre_offset(train)
    out = {}
    for k in [4,6,8]:
        ids = subset(v,k)
        out[str(k)] = dict(ids=ids.tolist(),same=compare(v,hold,ids,offset),
                           other=compare(v,other,ids,offset))
    return dict(fits=out,alignment=angle_check(geometry(),v))


def centre_offset(train):
    return train.mean(axis=0)-train.mean()


def chart_test(y,geo):
    ids = subset(geo,4)
    x,p = reconstruct(geo,y[:,ids],ids,np.zeros(12))
    all_xyz,_ = reconstruct(geo,y,np.arange(12),np.zeros(12))
    # Remove the local detector from BOTH estimation and scoring.
    external = []
    for i,row in enumerate(y):
        remote = np.delete(np.arange(12),i%12)
        keep = remote[subset(geo[remote],4)]
        external.append(evaluation(geo[remote],row[None,remote],
                                   np.searchsorted(remote,keep),np.zeros(11))['rms'])
    return dict(ids=ids.tolist(),fits=compare(geo,y,ids,np.zeros(12)),
                external_rms=rms(np.array(external)),
                rms_all=rms(all_xyz@design(geo).T-y),
                positions=x.tolist(),full=all_xyz.tolist(),pred=p.tolist())


def run():
    data = json.loads((HERE/'delay_readings.json').read_bytes())
    out = {}
    geo = geometry()
    for stat in ['observed','odds','template','noise']:
        a,b = [table(data,m,stat)[0] for m in ('loops','electric')]
        result = {}
        for name,y in [('loops',a),('electric',b)]:
            result[name] = dict(counts=table(data,name,stat)[1],
                small=table(data,name,stat,1)[1],all=study(y),held=study(y[24:]),
                chart=chart_test(y,geo))
        if stat!='noise':
            result['training'] = training(a[:24],a[24:],b[24:])
        out[stat] = result
    return out


if __name__=='__main__':
    data = run()
    (HERE/'delay_chart.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for stat,part in data.items():
        for name in ['loops','electric']:
            r = part[name]
            c = r['chart']
            print(stat,name,r['counts'],np.round(r['all']['lower_rms'],2),round(c['rms_all'],2),
                  np.round([q['rms'] for q in c['fits']],2),round(c['external_rms'],2))
        if stat=='noise':
            continue
        a = part['training']['alignment']
        print('angles',a['mean_error'],a['max_error'])
        for k,f in part['training']['fits'].items():
            print(f['ids'],np.round([r['rms'] for r in f['same']],2),
                  np.round([r['rms'] for r in f['other']],2))
