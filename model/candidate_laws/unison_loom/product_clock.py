"""An optical interval from two instruments. See PRODUCT.md."""
import json
from dataclasses import dataclass

import numpy as np

from . import phase_records as pr, reader
from .phase_optical import TRIAL
from .latency import packet
from .law import HERE

LOG2 = np.log(2.)
MARGIN = 1.e-8
COST = 32
LIMIT = np.log(COST/.05)
DIRECT = 2*np.pi*json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']/np.log(3.)


@dataclass
class Panel:
    key: str
    kick: np.ndarray
    weight: np.ndarray
    slope: np.ndarray
    x: np.ndarray
    y: np.ndarray

    def first(self, n):
        return Panel(self.key,self.kick[:,:n-1],self.weight[:n-1],self.slope[:n-1],
                     self.x[:n-1],self.y[:n-1])


def filters(info,tape,signs,j,C,n,alternative):
    """The two filters see only the contrasts and the transaction record."""
    z = (tape['lo']-tape['hi'])/2
    if alternative:
        from .reach import independent
        cc = independent(info,np.sqrt(1/3)*z[0],j[:n])
        B = C*(6/abs(C).sum(axis=0))
        drive = (2*cc[:,:,1]-3*cc[:,:,3])/5
        field = np.cumsum(j[:n]-drive@B.T/3,axis=0)
    else:
        pred = reader.replay(info,dict(lo=z,hi=-z),signs!=0,stop=n)
        cc,field = pred['loop'],pred['electric']
    b = cc[:,:,2]+1j*cc[:,:,3]
    v = (field@C)[:-1]/2
    a = b[1:]*b[:-1].conj()*np.exp(1j*v/3)
    return (2*cc[:-1,:,1]-3*cc[:-1,:,3])/5,a.real,v


def panel(key,n=80,method='both'):
    info,tape,signs,j,o,c,z,B = packet(key)
    C = np.sign(B)
    t = min(n,len(c))-1
    b = tape['rate'][:,:,2]+1j*tape['rate'][:,:,3]
    y = b[1:t+1]*b[:t].conj()
    near = o[:t]+j[:t]-c[:t]
    if method=='meters':
        # Select using two independent reports of the same change.
        w = near
        test = np.vstack([np.zeros_like(c[:1]),c[:t-1]])+j[:t]-o[1:t+1]
        v = np.full(t,6.)
        v[0] = 3.
        # Subtract pure selection noise in the
        # filter strength, keeping a positive predictable scale.
        size = np.maximum(0.,(w*w).sum(1)-6*w.shape[1])
        a = np.sin(o[1:t+1]@C/6)
        u = np.ones_like(a)
        x = c[:t]@C/2
    else:
        drive,a,u = filters(info,tape,signs,j,C,n,method=='alternative')
        w = drive@B.T
        size = (w*w).sum(1)
        v = np.full(t,6.)
        test = near
        if method=='close':
            x = c[:t]@C/2
        elif method=='open':
            x = o[1:t+1]@C/2
        else:
            x = (c[:t]+o[1:t+1])@C/4
    m = w@B
    terms = np.stack([(test*w).sum(1),(m*z[:t]).sum(1),v*(w*w).sum(1),
                      (m*m).sum(1)*39/25,size])
    return Panel(key,terms,a,u,x,y)


def turn_rows(p,steps=512,maximum=1.):
    """Lower bound the log phase score for all d in each cell."""
    grid = np.linspace(0.,maximum,steps+1)
    h,u,x,y = p.weight,p.slope,p.x,p.y
    # sin((d-1/3)u) Im(y exp(i d x)) is a difference of cosines.
    pos,neg = x-u,x+u
    a = y*h*np.exp(1j*u/3)/72
    b = -y*h*np.exp(-1j*u/3)/72
    delta = maximum/steps
    bound = delta**2/8*np.sum(abs(a)*(pos**2+neg**2),axis=1)+MARGIN
    step1,step2 = np.exp(1j*delta*pos),np.exp(1j*delta*neg)
    out = np.empty((len(grid),len(y)))
    for i in range(len(grid)):
        out[i] = (a.real+b.real).sum(1)
        a *= step1
        b *= step2
    z = np.minimum(out[:-1],out[1:])-bound
    return (LOG2-np.logaddexp(0.,-2*z)).T


def kick_log(row,b):
    a,c,v,u,w = row
    tilt = w*(1/3-b)/2
    return tilt*(a-b*c-.5*tilt)/(v+u*b*b)


def kick_limits(row):
    """Return one-sided minima through any finite b, including 0 and infinity."""
    a,c,v,u,w = row
    # Numerator A+B b+C b² over v+u b².
    A = w/6*(a-w/12)
    B = w/6*(-c+w/4)-w/2*(a-w/12)
    C = w/2*(c-w/4)
    if min(u,v)<=0:
        raise ValueError('no scale information')
    def below(x):
        return np.minimum(A/v,kick_log(row,x))
    def above(x):
        return np.minimum(C/u,kick_log(row,x))
    if B>=0:
        return below,above
    # Negative derivative at zero. Unique positive minimum.
    y = C*v-A*u
    root = np.hypot(y,np.sqrt(u*v)*B)
    minimum = -B*v/(root+y) if y>=0 else (root-y)/(-B*u)
    return (lambda x:kick_log(row,np.minimum(x,minimum)),
            lambda x:kick_log(row,np.maximum(x,minimum)))


def stack(panels,turns):
    length = max(len(q) for q in turns)
    add = lambda x:sum(np.pad(y,((0,length-len(y)),(0,0))) for y in x)
    return add([p.kick.T for p in panels]),add(turns)


def losses(row,turn,logs,maximum=1.):
    """Cover every product in each bin, including the two unbounded tails."""
    grid = np.linspace(0.,maximum,len(turn)+1)
    below,above = kick_limits(row)
    p = np.exp(logs[:,None])/9
    low = below(p/np.where(grid[:-1]==0,1.,grid[:-1]))
    low[:,0] = min(below(1.),above(1.))
    high = above(p/grid[1:])
    # If d=0, a positive product is impossible. The first bin includes 0.
    logb = np.maximum(np.vstack([np.full_like(low[:1],-np.inf),high]),
                      np.vstack([low,np.full_like(low[:1],-np.inf)]))
    return np.logaddexp(logb,turn).min(axis=1)-LOG2-MARGIN


def cost(kick,turn,step=.005,maximum=1.):
    logs = np.arange(-round(2/step),round(2/step)+1)*step
    return np.stack([losses(row,a,logs,maximum) for row,a in zip(kick,turn,strict=True)])


def lower(table,step,g,sign=1):
    """Relax the endpoint constraints outward, even on exact grid boundaries."""
    if sign==-1:
        table = table[:,::-1]
    n,k = table.shape
    # A source bin i can precede destination j only when
    # (i+1-j)*step >= 2g, except for either infinite end.
    jump = int(np.ceil(2*g/step-1.e-8))-1
    i = np.clip(np.arange(k)+jump,0,k-1)
    i[0] = 0
    weights = np.linspace(0,1,21)[:,None]
    value = np.zeros((len(weights),k))
    for t,y in enumerate(table):
        prev = np.minimum.accumulate(value[:,::-1],axis=1)[:,::-1]
        value = prev[:,i]+y*(weights if t%2==0 else 1-weights)
    return value.min(axis=1)


def evidence(tables,step,g,sign=1):
    values = sum(lower(t,step,g,sign) for t in tables)
    w = np.linspace(0,1,len(values))
    def xlog(x):
        return x*np.log(np.where(x>0,x,1))
    rhs = values-xlog(w)-xlog(1-w)-LOG2
    j = int(rhs.argmax())
    return dict(rate=float(sign*g),lower_log=float(rhs[j]),weight=float(w[j]),
                parity=[float(values[-1]),float(values[0])])


def limit(tables,step,sign):
    if evidence(tables,step,4.,sign)['lower_log']<=LIMIT:
        return None
    lo,hi = 0.,4.
    for _ in range(14):
        mid = (lo+hi)/2
        if evidence(tables,step,mid,sign)['lower_log']>LIMIT:
            hi = mid
        else:
            lo = mid
    return hi


def summary(tables,step):
    slopes = [0.,.0001,TRIAL,DIRECT]
    result = dict(ages=[len(t) for t in tables],step=step)
    result['tests'] = {k:evidence(tables,step,g) for k,g in
                       zip(('steady','slow','trial','direct'),slopes,strict=True)}
    result['tests']['reverse'] = evidence(tables,step,TRIAL,sign=-1)
    result['expansion'] = limit(tables,step,1)
    result['contraction'] = limit(tables,step,-1)
    return result


def report(level=2):
    keys = [pr.name(l,b) for l,b in pr.BOOKINGS if l==level]
    base = [panel(k) for k in keys]
    results = {}
    def joint(label,ps,steps=512,h=.01,maximum=1.):
        k,d = stack(ps,[turn_rows(p,steps,maximum) for p in ps])
        table = cost(k,d,h,maximum)
        results[label] = summary([table],h)
        return table
    main = joint('joint',base,1024,.005)
    for n in (24,60):
        results[f'through{n}'] = summary([main[:n-1]],.005)
    if level==2:
        joint('finer',base,1024,.0025)
        joint('larger',base,1024,.005,2.)
        joint('shorter',base[1:])
        tabs = [joint(k,[p]) for k,p in zip(keys,base,strict=True)]
        results['separate'] = summary(tabs,.01)
        for method in ['meters','alternative','close','open']:
            others = [panel(k,method=method) for k in keys]
            joint(method,others,1024,.005)
            if method=='alternative':
                results['comparison'] = {key:[float(np.max(abs(getattr(p,u)-getattr(q,u))))
                                             for u in ('slope','weight','kick')]
                                         for key,p,q in zip(keys,base,others,strict=True)}
    return results


if __name__=='__main__':
    doc = {f'L{i}':report(i) for i in [1,2]}
    (HERE/'product_clock.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for k,r in doc['L2'].items():
        if k!='comparison':
            print(k,r['ages'],r['expansion'],r['contraction'],
                  [round(v['lower_log'],3) for v in r['tests'].values()])
    print(doc['L2']['comparison'])
