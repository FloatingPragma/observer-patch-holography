"""Close a return-to-loop causal comparison on one sender's own contact clock."""
from math import exp,expm1,log1p
import json
import numpy as np
from scipy.optimize import brentq

from . import reader
from .bearing_budget import GAMMA
from .latency import packet
from .load_signal import Visits, four
from .loop_timing import mean, omit, path_statistics
from .remote_trips import HERE
from .remote_loops import support

KEY = 'L2-8093'
HOME = 168
SEAM = 304


def paths(book,seam=SEAM):
    """Store a first local comparison chain to each home. Zero is the source occurrence."""
    past = {}
    for lag in range(book.T):
        for edge,(a,b) in zip(book.edge,book.pair,strict=True):
            if lag==0 and edge==seam:
                if seam==SEAM and HOME not in (a,b):
                    raise ValueError('different source')
                past[a] = past[b] = [(lag,edge)]
            if (a in past)!=(b in past):
                if b in past:
                    a,b = b,a
                past[b] = past[a]+[(lag,edge)]
        if len(past)==book.n:
            return past
    raise ValueError('incomplete paths')


def groups(info,book,d):
    path = paths(book)
    faces = np.array(info['faces'])
    stations = []
    for g,dist in enumerate(d):
        holders = np.flatnonzero((faces==g).any(axis=1)).tolist()
        who = min(holders,key=lambda x:(path[x][-1][0],x))
        gap = lambda x:int(dist-path[x][-1][0])
        stations.append(dict(corner=g,d=int(dist),home=who,k=gap(who),
                        least=gap(min(holders)),everyone=min(map(gap,holders)),via=path[who]))
    def at(label):
        return np.array([s[label] for s in stations])
    masks = dict(one=at('k')>=1,all_holders=at('everyone')>=1,
                 spare=at('k')>=2,two=at('k')>=2,least=at('least')>=1)
    return stations,{k:(d>=2)&v for k,v in masks.items()}


def compare(address,info,tape,j,B,row,groups):
    # Keep the clock set by this address. The reader changes one current kick only.
    start = row['contact'][0]
    end = start+15
    if end>len(j) or row['contact']!=[start,SEAM] or start!=address:
        raise ValueError('wrong contact')
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    base = omit(j[:end],[row],[3])
    actual,err = mean(info,z,j[:end])
    y = tape['rate'][:end]
    tests = {}
    for label,ledger in [('absent',base),('early',base+np.roll(j[:end]-base,-1,axis=0)),
                         ('late',base+np.roll(j[:end]-base,1,axis=0))]:
        rival,gap = mean(info,z,ledger)
        err = max(err,gap)
        diff = (actual-rival)[start-1:]
        V = reader.S*np.sum(diff**2,axis=2)
        R = reader.S*np.sum(diff*(y-rival)[start-1:],axis=2)
        tests[label] = {k:path_statistics(V,R,start,mask,1) for k,mask in groups.items()}
        if label=='absent':
            d,earliest = support(B,[dict(row,moves=row['moves'][-1:],path=row['path'][-2:])],end)
            blind = np.arange(end)[:,None]<earliest
            if np.any(np.abs((actual-rival)[blind])>1.e-11):
                raise ValueError('early dependence')
    return dict(start=start,end=end,error=err,tests=tests)


def bound(gap,k):
    # For a positive de Sitter H, dimensionless h = H times the sender period.
    if gap<=0 or k<=0:
        raise ValueError('positive times required')
    return brentq(lambda h:exp(-gap*h)+expm1(-k*h),0.,1.)


def run():
    info,tape,_,j,_,_,_,B = packet(KEY)
    book = Visits(KEY)
    repeats = [r for r in book.scan()[1] if four(r) and r['path']==[168,171,169,171,168]]
    first,second = repeats
    if first['kind']!=second['kind'] or first['kind']!=1:
        raise ValueError('different discrepancy')
    d,_ = support(B,[dict(first,moves=first['moves'][-1:],path=first['path'][-2:])],66)
    stations,masks = groups(info,book,d)
    if not np.array_equal(masks['spare'],masks['two']):
        raise ValueError('different guards')
    gap = second['contact'][0]-first['contact'][0]
    fitted = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['log_delay_scale']
    controls = {}
    for name,h in [('area',GAMMA),('matched',fitted)]:
        b = exp(-h*gap)
        controls[name] = dict(rate=h,first_flight_limit=-log1p(-b)/h,
                reach=b,lag_needed=1+log1p(-b)/h)
    return dict(stations=stations,limits=[bound(gap,k) for k in (1,2)],controls=controls,
                earlier=compare(36,info,tape,j,B,first,masks),
                later=compare(51,info,tape,j,B,second,masks))


if __name__=='__main__':
    doc = run()
    (HERE/'contact_cone.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc['controls'],doc['limits'])
    for episode in ['earlier','later']:
        print(episode)
        for k,t in doc[episode]['tests'].items():
            print(k,[(x['corners'],x['first'],round(x['final'],2),round(x['V'],2)) for x in t.values()])
