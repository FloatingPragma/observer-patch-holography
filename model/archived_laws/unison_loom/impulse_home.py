"""Local forecast from a single home's three contacts and three loop readings."""
from dataclasses import dataclass
import json
import numpy as np
from scipy.stats import chi2,norm

from ..chime import memory
from . import balance, cutoff_paths, reader
from .law import HERE, BOOKINGS
from .latency import packet


@dataclass
class Home:
    gain: np.ndarray
    opening: np.ndarray
    close: np.ndarray
    loop: np.ndarray
    force: np.ndarray


def local(info,raw,h):
    """Unpack only h's own commitment blocks, excluding the stop bit and sign."""
    mesh = reader.layout(info)
    edges = memory.chart(info)[2][h]
    side = np.where(mesh.pair[edges,0]==h,1,-1)
    order = np.where(side==1,mesh.slot[edges,0],mesh.slot[edges,1])
    if not np.array_equal(np.sort(order),np.arange(3)):
        raise ValueError('home needs three appointments')
    c = raw[:,:3].astype(int)[:,order]
    j = (c//3%3-c//27)*side
    block = np.ascontiguousarray(raw[:,3:-2]).view('<f8')
    lo,hi,rates,close = np.split(block,[3,6,18],axis=1)
    traces = rates.reshape(len(rates),3,4)
    z = (2*traces[:,:,1]-3*traces[:,:,3])/5
    corners = info['faces'][h]
    # The signed detector calibration and the address map are supplied.
    C = balance.loops(info,balance.design(info)[0])
    B = (C*(6/abs(C).sum(0)))[np.ix_(edges,corners)]
    if np.count_nonzero(B)!=6 or np.any(side@B):
        raise ValueError('incomplete corner panel')
    # Meter copies are in face order, independent of the order of contacts.
    return Home(j,(lo+hi)/2,close,z,B/3)


def combine(x,P,y):
    """Fuse an unbiased estimate with an independent reading of variance three."""
    M = np.eye(3)*3
    W = np.linalg.solve(P+M,P)
    R = P-W@P
    return x+W@(y-x),(R+R.T)/2


def stream(data,source=1.,strength=1.):
    K = data.force*strength
    Q = 3*balance.ALPHA*K@K.T
    mean,P = np.zeros(3),np.zeros((3,3))
    for t in range(len(data.gain)-1):
        mean,P = combine(mean,P,data.opening[t])
        mean = mean+source*data.gain[t]-K@data.loop[t]
        mean,P = combine(mean,P+Q,data.close[t])
        yield mean,P+3*np.eye(3)


def score(data,source=1.,strength=1.):
    rows = list(stream(data,source,strength))
    x,S = (np.array(u) for u in zip(*rows,strict=True))
    residual = data.opening[1:]-x
    err = np.linalg.solve(np.linalg.cholesky(S),residual[...,None])[...,0]
    return np.array([err.size,np.sum(err**2),np.sum(residual**2),
                     np.sum(np.linalg.slogdet(S)[1]),np.trace(S,axis1=1,axis2=2).sum()])


def summary(row):
    n,r,u,logdet,trace = row
    return dict(n=int(n),chi2=float(r),upper=float(chi2.sf(r,n)),rmse=float(np.sqrt(u/n)),
                expected_rmse=float(np.sqrt(trace/n)),loss=float((r+logdet)/2))


def panel(d):
    err = d.opening[1:]-d.close[:-1]
    u = float(np.sum(err**2))
    return dict(reference=score(d),no_force=score(d,1,0),reverse=score(d,1,-1),
                no_gain=score(d,0,1),copy=np.array([err.size,u/6,u,err.size*np.log(6),6*err.size]))


def direction(data):
    # Changing the source coefficient shifts the innovations by a known
    # vector conditional on the transfers, independently of meter noise.
    mu,S = (np.array(v) for v in zip(*stream(data),strict=True))
    zero,_ = (np.array(v) for v in zip(*stream(data,0),strict=True))
    m = mu-zero
    weight = np.linalg.solve(S,m[...,None])[...,0]
    return np.array([(m*weight).sum(),((data.opening[1:]-zero)*weight).sum(),
                     np.count_nonzero(data.gain[:-1])])


def response(rows):
    power,dot,count = sum(rows)
    row = dict(moves=int(count),power=power,dot=dot)
    if power:
        mean = dot/power
        delta = norm.ppf(.975)/np.sqrt(power)
        row.update(estimate=mean,interval=[mean-delta,mean+delta],
                   zero_z=dot/np.sqrt(power),unit_z=(dot-power)/np.sqrt(power))
    return row


def separate(faces):
    chosen,used = [],set(faces[0]+faces[-1])
    for h,f in enumerate(faces):
        if not used.intersection(f):
            chosen.append(h)
            used.update(f)
    return chosen


def run():
    raw,projection = {},{}
    for l,s in BOOKINGS:
        k = f'L{l}-{s}'
        info = packet(k)[0]
        _,_,(_,blocks,_) = cutoff_paths.archive(k)
        ends = [0,len(info['faces'])-1]
        if set(info['faces'][0])&set(info['faces'][-1]):
            raise ValueError('shared corner noise')
        picked = separate(info['faces'])
        homes = {h:local(info,blocks[:,h],h) for h in ends+picked}
        raw[k] = {str(h):panel(homes[h]) for h in ends}
        panels = [panel(homes[h]) for h in picked]
        raw[k]['extra'] = {name:sum(p[name] for p in panels) for name in panels[0]}
        projection[k] = {str(h):direction(homes[h]) for h in ends}
        projection[k]['extra'] = sum(direction(homes[h]) for h in picked)
    def pool(rows):
        return {name:summary(sum(r[name] for r in rows)) for name in rows[0]}
    out = {k:{h:pool([row]) for h,row in v.items()} for k,v in raw.items()}
    for l in [1,2]:
        tag = f'L{l}'
        for h in ['0',str(20*4**l-1),'both','extra','union']:
            rows = [row for k,v in raw.items() if k.startswith(tag)
                    for a,row in v.items() if h in (a,'union') or (h=='both' and a!='extra')]
            out.setdefault(tag,{})[h] = pool(rows)
            moves = [r for k,v in projection.items() if k.startswith(tag) for a,r in v.items()
                     if h in (a,'union') or (h=='both' and a!='extra')]
            out[tag][h]['response'] = response(moves)
        out[tag]['additional_homes'] = separate(packet(next(k for k in raw if k.startswith(tag)))[0]['faces'])
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'impulse_home.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    for name in ['L1','L2']:
        for key,pane in doc[name].items():
            if key!='additional_homes':
                print(name,key,pane['reference']['n'],pane['reference']['upper'],pane['response'])
