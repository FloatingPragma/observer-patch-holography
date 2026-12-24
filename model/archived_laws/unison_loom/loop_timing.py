"""Response timing from measured loops and a calibrated null forecast."""
import json
import numpy as np
from scipy.special import ndtr

from . import reader, reach
from .field_tag import predict
from .latency import packet
from .load_signal import four
from .remote_trips import KEYS, END, HERE, Visits, pulse, exact
from .remote_loops import components, fit, support


def mean(info,z,gains):
    y = predict(reader.layout(info),z,gains)
    gap = np.max(abs(y-reach.independent(info,z,gains)))
    if gap>1.e-5:
        raise ArithmeticError(str(gap))
    return y,float(gap)


def omit(j,rows,which):
    rival = j.copy()
    for r in rows:
        if not r['sent']:
            continue
        for i,(t,e,x) in enumerate(pulse(r)):
            if i in which:
                if rival[t,e]!=x:
                    raise ValueError('duplicate or wrong signed transfer')
                rival[t,e] = 0
    return rival


def separate(key):
    info,tape,_,j,_,_,_,B = packet(key)
    rows,_,_ = exact(Visits(key))
    j = j[:END]
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    d,_ = support(B,rows,len(j))
    use = (d>=2)&(np.arange(len(j))[:,None]>=max(r['contact'][0] for r in rows))
    yes,err = mean(info,z,j)
    held = tape['rate'][:len(j)][use]
    result = {}
    for label,which in [('origin',[0,3]),('reflector',[1,2]),('all',range(4))]:
        other,gap = mean(info,z,omit(j,rows,which))
        err = max(err,gap)
        for name,s in [('both',slice(None)),('triplet',slice(0,2)),('doublet',slice(2,4))]:
            result[label+'_'+name] = components(yes[use][:,s],other[use][:,s],held[:,s])
    return result,err


def path_statistics(energy,response,start,group,count):
    v = np.cumsum(energy[:,group].sum(axis=1))
    log_ratio = np.cumsum(response[:,group].sum(axis=1))-v/2
    bound = np.log(count/.05)
    hit = np.flatnonzero(log_ratio>=bound)
    prior = np.flatnonzero(v>1.e-14)
    return dict(corners=int(group.sum()),first=start+int(hit[0]) if len(hit) else None,
                sensitivity=start+int(prior[0]) if len(prior) else None,
                final=float(log_ratio[-1]),peak=float(log_ratio.max()),V=float(v[-1]),
                power_last=float(ndtr((v[-1]/2-bound)/np.sqrt(v[-1]))) if v[-1]>0 else 0.)


def individual(key,address,*,last_only=False,repeat=False):
    info,tape,_,j,_,_,_,B = packet(key)
    row, = [r for r in Visits(key).scan()[1] if four(r) and r['launch']==address]
    start = address[0]
    stop = start+17 if repeat else min(len(j),END)
    if len(j)<stop:
        raise ValueError('missing horizon')
    z = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    actual,a = mean(info,z,j[:stop])
    empty,b = mean(info,z,omit(j[:stop],[row],[3] if last_only else range(4)))
    changed = dict(row,moves=row['moves'][-1:],path=row['path'][-2:]) if last_only else row
    d,earliest = support(B,[changed],stop)
    if np.any(np.abs((actual-empty)[np.arange(stop)[:,None]<earliest])>1.e-11):
        raise ValueError('early effect')
    # The report at the launch is included. Later lags are relative to that write.
    delta = (actual-empty)[start-1:]
    V = reader.S*np.sum(delta*delta,axis=-1)
    H = reader.S*np.sum(delta*(tape['rate'][start-1:stop]-empty[start-1:]),axis=-1)
    out = dict(key=key,contacts=row['moves'],route=row['path'],through=stop,check=max(a,b),
               distance=d.tolist(),first_allowed=(earliest+1).tolist())
    def test(group,count):
        return path_statistics(V,H,start,group,count)
    if repeat:
        both = d>=2
        even = np.arange(len(d))%2==0
        groups = [d==0,d>0,both,both&even,both&~even]
        out['groups'] = {k:test(group,5) for k,group in zip(
            ['on','off','distant','even','odd'],groups,strict=True)}
    else:
        out['rings'] = [test(d==i,12) for i in range(12)]
        if d.max()>11:
            raise ValueError('unbooked ring')
        if address==[21,307]:
            out['corners'] = [test(np.arange(len(d))==i,len(d)) for i in range(len(d))]
    return out


def run():
    separate_results = [separate(key) for key in KEYS]
    totals = {k:fit([row[k] for row,_ in separate_results]) for k in separate_results[0][0]}
    arrivals = dict(isolated=individual('L2-8093',[21,307]),
                    sender=individual('L2-7093',[5,4]),
                    earlier=individual('L2-8093',[34,304],repeat=True),
                    later=individual('L2-8093',[49,304],repeat=True),
                    final=individual('L2-8093',[49,304],repeat=True,last_only=True))
    return dict(components={key:row for key,row in zip(KEYS,separate_results,strict=True)},
                totals=totals,arrivals=arrivals)


if __name__=='__main__':
    doc = run()
    (HERE/'loop_timing.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,v in doc['totals'].items():
        print(k,*(round(v[n],3) for n in ['gain','sd','z']))
    for k,v in doc['arrivals'].items():
        g = v['rings'] if 'rings' in v else v['groups'].values()
        print(k,v['check'],[(x['first'],round(x['final'],2),round(x['V'],1)) for x in g])
        if 'corners' in v:
            print('corners',[(i,v['distance'][i],s['first']) for i,s in enumerate(v['corners']) if s['first']][:24])
