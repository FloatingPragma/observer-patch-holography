"""An exact three-space drawing of two full layers and four intermediate records."""
import json
from math import log,pi,expm1
import numpy as np

from .diamonds import order
from .remote_trips import KEYS,HERE


ANCHORS = np.array([0,244,256,303])
UNIT = 30000
GAP = 13


def positions(past):
    masks = past.T@np.array([1,2,4,8])
    if sorted(set(masks))!=list(range(1,15)) or not np.array_equal(masks[ANCHORS],[1,2,4,8]):
        raise ValueError('not a complete panel')
    v = UNIT*np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    sites = (past.T@v)//past.sum(0)[:,None]
    shift = np.arange(len(masks))
    shift[ANCHORS]=0
    sites[:,0] += shift
    if len(np.unique(sites,axis=0))!=len(masks):
        raise ValueError('duplicate site')
    return masks,sites


def triangle(d,sites,ratio):
    # Every cross relation in this induced order, including the 320 by 320 block.
    # Rational distances squared and conformal time squared in integer units.
    t = np.array([0,GAP,2*GAP])
    homes = np.r_[np.arange(320),ANCHORS,np.arange(320)]
    q = np.repeat(t,[320,4,320])
    time = np.repeat(np.array([-2*UNIT-ratio,0,2*UNIT-ratio]),[320,4,320])
    lag = q[None,:]-q[:,None]
    dist = d[homes[:,None],homes]
    actual = lag>=dist
    x = sites[homes]
    sq = np.sum((x[:,None]-x[None,:])**2,axis=2)
    signed = (time[None,:]-time[:,None])**2-sq
    if np.any(actual!=((lag>0)&(signed>=0))):
        raise ValueError('does not realize induced order')
    return dict(comparable=int(actual.sum()),incomparable=int(len(homes)*(len(homes)-1)//2-actual.sum()),
                minimum_gap_squared=int(np.min(np.abs(signed[np.triu_indices(len(q),1)]))))


def scan(d,sites,gamma):
    # Use identical locations for all other versions, without fitting again.
    radius2 = np.sum((sites[:,None]-sites[None,:])**2,axis=2)/UNIT**2
    def elapsed(start,end):
        if gamma==0:
            return (end-start)*2/GAP
        return 4*(np.exp(-gamma*start)-np.exp(-gamma*end))/(-expm1(-gamma*2*GAP))
    def checks(actual,pred):
        return [int((actual&~pred).sum()),int((pred&~actual).sum())]
    later={}
    earlier={}
    for k in range(1,GAP+1):
        later[k]=checks(d[ANCHORS]<=k,radius2[ANCHORS]<=elapsed(GAP,GAP+k)**2)
        earlier[k]=checks(d[:,ANCHORS]<=k,radius2[:,ANCHORS]<=elapsed(GAP-k,GAP)**2)
    total = np.zeros(2,np.int64)
    for start in range(2*GAP):
        for end in range(start+1,2*GAP+1):
            total += checks(d<=end-start,radius2<=elapsed(start,end)**2)
    return dict(earlier=earlier,later=later,all_errors=total.tolist(),
                all_trials=2*GAP*(2*GAP+1)//2*len(sites)**2)


def run():
    receipts = {}
    theta=json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    base = None
    for key in KEYS:
        y,ds = order(key)
        d=ds['parents']
        if len(y)<27:
            raise ValueError('missing observations')
        if base is not None and not np.array_equal(base,d):
            raise ValueError('different commitments')
        base=d
        receipts[key] = dict(earlier_detections=int(np.count_nonzero(y[0])),
                             middle=y[GAP,ANCHORS].tolist(),later_detections=int(np.count_nonzero(y[2*GAP])))
    masks,sites = positions(d[:,ANCHORS].T<=GAP)
    gamma = log(11/9)/GAP
    control = np.roll(sites,160,axis=0)
    wrong = np.sum((control[ANCHORS,None]-control[None,:])**2,axis=2)<(2*UNIT)**2
    table = dict(anchors=ANCHORS.tolist(),receipts=receipts,early_masks=masks.tolist(),
                 reassigned_errors=int(np.count_nonzero(wrong!=(d[ANCHORS]<=GAP))),
                 clock_conversion=gamma*log(3)/(theta*2*pi),gamma=gamma)
    for tag,n in [('growing',1),('flat',0),('contracting',-1)]:
        table[tag]=dict(**triangle(d,sites,n*UNIT//5),**scan(d,sites,n*gamma))
    return table


if __name__=='__main__':
    doc=run()
    (HERE/'diamond_sky.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for name in ['growing','flat','contracting']:
        row=doc[name]
        print(name,row['comparable'],row['incomparable'],row['later'],row['all_errors'])
    print(doc['clock_conversion'],doc['reassigned_errors'])
