"""An order obstruction to a common moving response, with no radius assignment."""
import json
from itertools import combinations
import numpy as np
from scipy.special import ndtr

from .profile_fit import HERE, KEYS, Panel, panels

RATES = [.015,.025,.035,.05,.075,.1,.2,.4,1.,3.]


def electric(keys=KEYS[4:],channel='pair'):
    files = json.loads((HERE/'profile_electric.json').read_bytes())
    data = [files[k] for k in keys]
    avg = lambda k: np.mean([d[k] for d in data],axis=0)
    n,m = avg('closing').shape
    a,b = np.triu_indices(m)
    v = np.zeros((n,m,m))
    v[:,a,b] = v[:,b,a] = avg('covariance')/len(data)
    y = (avg('closing')+avg('opening'))/2
    mu,base = avg('guide'),avg('offset')
    if channel=='noise':
        y = avg('closing')-y
        mu,base = np.zeros_like(y),np.zeros_like(y)
    if channel in ('closing','opening'):
        y = avg(channel)
    else:
        v /= 2
    p = Panel(mu,y,y+base,v,avg('cos'),avg('hops'),avg('count')*len(data))
    if not np.allclose(p.cos,panels().cos):
        raise ValueError('angles differ')
    return p


def menu(n):
    return np.array([(a,a+width-1,k) for width in list(range(1,11))+[12]
                     for a in range(n) for k in range(width,n-a-width+1)],dtype=int).T


def guided(mean,variance):
    """Every choice uses only settings and the instrument covariance."""
    pairs = np.array(list(combinations(range(mean.shape[1]),2)))
    a,b,k = menu(len(mean))
    def sums(x):
        z = np.vstack([np.zeros(x.shape[1]),x.cumsum(axis=0)])
        return z[b+1]-z[a],z[b+k+1]-z[a+k]
    u,v = sums(mean)
    left,right = sums(variance)
    i,j = pairs.T
    z = (u[:,i]-v[:,j])/np.sqrt(left[:,i]+right[:,j])
    candidates = {}
    for g in RATES:
        gap = -np.expm1(-g*k)
        early = np.exp(-g*b)*gap
        late = np.exp(-g*a)*gap
        order = np.argsort(late)
        stops = np.searchsorted(late[order],early*(1-1.e-10))
        best = np.vstack([np.full(len(i),-np.inf),np.maximum.accumulate(-z[order],axis=0)])
        score = np.minimum(z,best[stops])
        # The relaxed search is an upper bound. Require a maximizer with
        # strictly ordered base windows before using that certificate.
        while True:
            h,r = np.unravel_index(int(score.argmax()),score.shape)
            if score[h,r]<=0:
                raise ValueError('no separating blocks')
            choices = order[:stops[h]]
            choices = choices[a[choices]>b[h]]
            if len(choices):
                l = choices[(-z[choices,r]).argmax()]
                actual = min(z[h,r],-z[l,r])
                if actual>=score[h,r]-1.e-10:
                    break
                score[h,r] = actual
            else:
                score[h,r] = -np.inf
        def block(t):
            return [int(a[t]+1),int(b[t]+1),int(k[t])]
        candidates[str(g)] = dict(bands=pairs[r].tolist(),early=block(h),late=block(l),
                                 margin=float(np.log(early[h]/late[l])))
    return candidates


def choose(p):
    return guided(p.mu,p.cov.diagonal(axis1=1,axis2=2))


def weights(p,case,stage,spread=0.):
    a,b,k = case[stage]
    i,j = case['bands']
    b = min(b,len(p.y)-k)
    if b<a:
        raise ValueError('no matching labels')
    w = np.zeros_like(p.y)
    s = 1 if stage=='early' else -1
    w[a-1:b,i] = s/(1+s*spread)
    w[a-1+k:b+k,j] = -s
    return w/(b-a+1)


def result(p,case,spread=0.):
    out = {}
    for stage in ['early','late']:
        w = weights(p,case,stage,spread)
        out[stage] = dict(**p.test(w),delta=float((w*p.y).sum()),se=float(p.error(w)))
    score = min(out[k]['z'] for k in out)
    out['tail10'] = min(1.,len(RATES)*float(ndtr(-score)))
    return out


def controls(p,rows):
    return {g:result(p,case) for g,case in rows.items()}


def run():
    loop = panels()
    volt = electric()
    out = {}
    for name,p in [('loop',loop),('electric',volt)]:
        choices = choose(p)
        data = dict(choices=choices,measured=controls(p,choices))
        for d in [.10,.20]:
            data[str(d)] = {g:result(p,row,d) for g,row in choices.items()}
        read = panels if name=='loop' else electric
        for i,k in enumerate(KEYS[4:]):
            data[k] = controls(read([k]),choices)
            data['omit_'+k] = controls(read([a for a in KEYS[4:] if a!=k]),choices)
        out[name] = data
    out['transfer'] = controls(volt,out['loop']['choices'])
    for name in ['closing','opening','noise']:
        out[name] = controls(electric(channel=name),out['electric']['choices'])
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'profile_clock.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for meter in ['loop','electric']:
        for g,c in doc[meter]['choices'].items():
            t = doc[meter]['measured'][g]
            print(meter,g,c['bands'],c['early'],c['late'],
                  np.round([t['early']['z'],t['late']['z']],3),'%.2g'%t['tail10'])
