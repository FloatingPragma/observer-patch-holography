"""Check independent electric and loop readings along measured load round trips."""
import json
import numpy as np

from . import balance, reader
from .law import HERE, BOOKINGS
from .latency import packet
from .load_signal import Visits, shuttle


def weights(key):
    info,tape,signs,j,o,c,z,B = packet(key)
    events = Visits(key).scan()[1]
    pairs = reader.layout(info).pair
    masks = {k:np.zeros_like(j) for k in ['out','there','back','in','mirror','all','silent','first24','quiet']}
    for row in events:
        if not shuttle(row):
            continue
        for i,((w,e),a,b) in enumerate(zip(row['moves'],row['path'][:-1],row['path'][1:],strict=True)):
            if sorted((a,b))!=pairs[e].tolist():
                raise ValueError('different path')
            signed = row['kind']*(1 if b<a else -1)
            mirror = i in [1,2]
            if row['sent']:
                if j[w-1,e]!=signed:
                    raise ValueError('wrong direction')
                cases = ['all',('out','there','back','in')[i]]
                if mirror:
                    cases.append('mirror')
                    if row['contact'][0]<=24:
                        cases.append('first24')
            elif mirror:
                if j[w-1,e]!=0:
                    raise ValueError('control has a transfer')
                cases = ['silent']
                if row['reunion']:
                    cases.append('quiet')
            else:
                continue
            for k in cases:
                if masks[k][w-1,e] not in (0,signed):
                    raise ValueError('conflicting orientations')
                masks[k][w-1,e] = signed
    return j,c-o+balance.H*z@B.T,B,masks


def project(w,observed,B):
    var = (2*np.sum(w*w)+balance.ALPHA*balance.H**2*np.sum((w@B)**2))/balance.S
    return np.array([np.count_nonzero(w),np.sum(w*observed),var],float)


def calculate(key):
    j,Y,B,masks = weights(key)
    result = {name:project(w,Y,B) for name,w in masks.items()}
    for k in ['mirror','all','in']:
        select = masks[k].copy()
        select[[0,-1]] = 0
        result[k+'_middle'] = project(select,Y,B)
        for step in (-1,1):
            other = np.roll(j,step,axis=0)
            diff = np.where(select!=0,j-other,0.)
            # Estimate b on Y=other + b*(j-other) over eligible reports.
            x = project(diff,Y-other,B)
            x[0] = np.sum(diff**2)
            result[k+('_late' if step==1 else '_early')] = x
    return result


def join(parts):
    table = {}
    for label in parts[0]:
        den,total,var = np.sum([x[label] for x in parts],axis=0)
        if den:
            table[label] = dict(weight=int(den),estimate=float(total/den),
                              sd=float(np.sqrt(var)/den),z=float(total/np.sqrt(var)))
    return table


def audit(keys):
    # Global weights give each physical measurement one vote across deliveries.
    inputs = []
    for key in keys:
        j,Y,B,masks = weights(key)
        info,tape,signs,_,o,c,z,_ = packet(key)
        alt = np.roll(o,-1,axis=0)-np.roll(c,1,axis=0)+balance.H*z@B.T
        inputs.append((Y,alt,B,masks['mirror'].copy(),masks['silent'].copy()))
    result = {}
    for window in ['whole','inside']:
        if window=='inside':
            for _,_,_,p,q in inputs:
                p[[0,-1]],q[[0,-1]] = 0.,0.
        n,m = (sum(np.count_nonzero(x[k]) for x in inputs) for k in [3,4])
        table = dict(positive_count=int(n),silent_count=int(m),readings={})
        for name,(a,b) in {'positive':(1/n,0.),'silent':(0.,1/m),'difference':(1/n,-1/m)}.items():
            stats = {}
            for label,u,v in [('current',1.,0.),('adjacent',0.,1.),('joint',.5,.5),('discrepancy',1.,-1.)]:
                if window=='whole' and v:
                    continue
                mean = variance = 0.
                for y,alt,B,p,q in inputs:
                    w = a*p+b*q
                    mean += np.sum(w*(u*y+v*alt))
                    closing = u*w-v*np.roll(w,-1,axis=0)
                    opening = -u*w+v*np.roll(w,1,axis=0)
                    loop = (u+v)*balance.H*(w@B)
                    variance += (np.sum(closing**2+opening**2)+balance.ALPHA*np.sum(loop**2))/balance.S
                stats[label] = dict(estimate=float(mean),sd=float(np.sqrt(variance)),z=float(mean/np.sqrt(variance)))
            table['readings'][name] = stats
        result[window] = table
    return result


def run():
    keys = [f'L2-{s}' for l,s in BOOKINGS if l==2]
    parts = [calculate(k) for k in keys]
    return dict(all=join(parts),omit6093=join(parts[1:]),audit=audit(keys),
                per_run={key:audit([key]) for key in keys})


if __name__=='__main__':
    table = run()
    (HERE/'return_meter.json').write_text(json.dumps(table,indent=2,allow_nan=False)+'\n')
    for k,r in table['all'].items():
        print(k,r['weight'],round(r['estimate'],4),round(r['sd'],4),round(r['z'],2),
              round(table['omit6093'].get(k,{}).get('z',0),2))
