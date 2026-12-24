"""Can home 0 identify later choices using just its own loop outcomes and shared settings?"""
import json
import numpy as np

from . import reader, later, bearing_budget as bb
from .field_tag import predict
from .law import HERE, BOOKINGS
from .latency import packet
from .reach import END, independent


def trial(key,*,check=False):
    info,tape,_,j,_,_,_,B = packet(key)
    cloud = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
    _,bearings,far = bb.test_map(info,B,cloud)
    mask = dict(bb.bulk_masks(bearings,far,cloud))['0.5']
    mesh = reader.layout(info)
    rows = cloud[:6]
    base,_,_ = later.changes(j[:END],rows)
    answer = sum(b<<i for i,(t,e,b) in enumerate(rows))
    z = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
    masks = {'shared':mask}
    for who in (0,319):
        masks[str(who)] = mask&np.isin(np.arange(mesh.corners),info['faces'][who])
    y = tape['rate'][:END]
    score = {k:[] for k in masks}
    for label in range(1<<len(rows)):
        trial = later.alternative(base,rows,label>>np.arange(len(rows))&1)
        if (label==answer)!=np.array_equal(trial,j[:END]):
            raise ValueError('wrong ledger word')
        mu = independent(info,z,trial) if check else predict(mesh,z,trial)
        loss = ((y-mu)**2).sum(axis=2)
        for k,v in masks.items():
            score[k].append(-reader.S/2*float(loss[v].sum()))
    result = {}
    for k,values in score.items():
        a = np.array(values)
        tail = int(np.sum(a>=a[answer]-1.e-8))
        result[k] = dict(tail=tail,p=tail/len(a),n=int(masks[k].sum()),
                         corners=np.flatnonzero(masks[k].any(axis=0)).tolist(),
                         advantage=float(a[answer]-max(np.delete(a,answer))),
                         scores=(a-max(a)).tolist())
    return dict(truth=answer,events=[[t+1,e] for t,e,b in rows],readings=result)


def run():
    return {f'L2-{s}':trial(f'L2-{s}') for l,s in BOOKINGS if l==2}


def pooled(data):
    """Count the exact tails without constructing four million detector histories."""
    result = {}
    for who in ['shared','0','319']:
        scores = []
        for r in data.values():
            x = np.asarray(r['readings'][who]['scores'])
            scores.append(x-x[r['truth']])
        a,b,c,d = scores
        left = np.add.outer(a,b).ravel()
        right = np.sort(np.add.outer(c,d).ravel())
        n = len(left)*len(right)
        count = int((len(right)-np.searchsorted(right,-1.e-8-left)).sum())
        result[who] = dict(tail=count,total=n,p=count/n)
    return result


def verify(data):
    """Recompute each response with a second multiplication order and block diagonalization."""
    second = {key:trial(key,check=True) for key in data}
    if pooled(data)!=pooled(second):
        raise ValueError('different score ranks')
    for key,row in data.items():
        for who,x in row['readings'].items():
            other = second[key]['readings'][who]
            np.testing.assert_allclose(other['scores'],x['scores'],atol=1.e-5,rtol=0.)
    return pooled(second)


if __name__=='__main__':
    data = run()
    print(verify(data))
    (HERE/'local_choices.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for k,r in data.items():
        print(k,r['truth'],[(who,v['n'],v['tail'],v['p'],round(v['advantage'],2))
                            for who,v in r['readings'].items()])
