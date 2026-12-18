"""Local hand after the last active write. See SEAL.md for the timing hypotheses."""
from hashlib import sha256
import json

import numpy as np

from ..chime import ports
from ..unison import versions
from . import balance, clock_fit as cf, reader
from .gap_clock import HASH, distances
from .law import HERE, BOOKINGS

THETA = np.pi/6
L1 = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
KEYS = [f'L{l}-{s}' for l,s in BOOKINGS]
DTYPE = np.dtype([('home',int), ('age',int), ('delay',int), ('offset',float),
                  ('cross',complex), ('plus',bool)])


def seal_bits(info, saved, digest, hops):
    n, T = len(info['faces']), info['passes']
    if sha256(saved['active_root'].tobytes()).hexdigest() != digest:
        raise ValueError('changed shared history')
    delay = hops.max(axis=1)+1
    local = saved['hand'][T:]
    if (not np.array_equal(saved['seal'], T+delay) or
            not np.array_equal(local!=0, np.arange(1,len(local)+1)[:,None]==delay) or
            np.max(np.abs(local))!=1):
        raise ValueError('wrong terminal reads')
    bits = local[delay-1, np.arange(n)]
    for h,row in enumerate(hops):
        routes = [(int(i),int(row[i]),None) for i in row.argsort()]
        versions.check_seal(routes,T,h,saved['active_root'][h],digest,
                            bits[h],saved['local_root'][h])
    return delay, bits


def delivered(key):
    path = HERE/'records'/key
    manifest = (HERE/'manifest.json').read_bytes()
    if sha256(manifest).hexdigest()!=HASH:
        raise ValueError('wrong manifest')
    record = json.loads(manifest)[key]
    for name,tag in record['files'].items():
        if sha256((path/name).read_bytes()).hexdigest()!=tag:
            raise ValueError('different archive')
    info,tape,readings,receipts = balance.receive(path)
    if receipts != record['receipts']:
        raise ValueError('different receipts')
    with np.load(path/'versions.npz',allow_pickle=False) as saved:
        delay,bits = seal_bits(info,dict(saved),receipts[0]['active_sha256'],
                               distances(info['neighbors']))
    return info,tape['lo']-tape['hi'],readings!=0,delay,bits


def design(info, diff, reset):
    # Only local pulses after the most recent active reset survive.
    mesh = reader.layout(info)
    T,n = reset.shape
    age = T-(reset*np.arange(1,T+1)[:,None]).max(axis=0)
    edge,sgn = balance.endpoints(info)
    v = np.tile(reader.RESET,(n,1))
    for i in range(T):
        ids = np.flatnonzero(age>=T-i)
        for j in range(3):
            e = edge[ids,j]
            z = sgn[ids,j]*diff[i,e]/np.sqrt(12.)
            t = np.expm1(1j*z)[:,None,None]
            k = mesh.port[e]
            turn = np.eye(5)+t*ports.P[k]+t.conj()*ports.Q[k]
            v[ids] = (turn@v[ids,:,None])[:,:,0]
    x = v[:,0]
    y = np.where(np.arange(n)%2,-1j,1)*v[:,3]
    return age,(abs(x)**2+abs(y)**2)/2,x.conj()*y


def read(key):
    info,diff,reset,delay,bits = delivered(key)
    age,a,c = design(info,diff,reset)
    out = np.empty(len(age),dtype=DTYPE)
    out['home'],out['age'],out['delay'] = np.arange(len(age)),age,delay
    out['offset'],out['cross'],out['plus'] = a,c,bits>0
    return out


def likelihood(d, phase):
    p = cf.plus(d,phase)
    if np.any(p < -1.e-11) or np.any(p>1+1.e-11):
        raise ValueError('invalid detector')
    with np.errstate(divide='ignore'):
        return np.log(np.where(d['plus'],p,1-p).clip(0,1)).sum(axis=-1)

def receipt(key, d):
    """Give a reusable record for each receiver. No other receiver reads its bit."""
    from . import seal_profile
    T = json.loads((HERE/'manifest.json').read_bytes())[key]['writes']
    prediction = (d['age']+d['delay'])*THETA
    ref = likelihood(d,prediction)
    still = d['age']*THETA
    even = d['home']%2 == 0
    forbid = d[(d['age']==0)&even&~d['plus']]['home']
    noisy = lambda angle: np.log(.01+.98*np.exp(logp(angle))).sum()
    def logp(angle):
        p = cf.plus(d,angle)
        with np.errstate(divide='ignore'):
            return np.log(np.where(d['plus'],p,1-p).clip(0,1))
    max_common = seal_profile.surface(d,d['age'],np.array([THETA]),0.,2048,1).max()
    rows = []
    for r, p in zip(d,cf.plus(d,prediction),strict=True):
        home,age,delay,off,cross,plus = r
        rows.append([int(home),T-int(age),T+int(delay),int(plus),float(off),
                     float(cross.real),float(cross.imag),float(p)])
    return dict(writes=T, plus=int(d['plus'].sum()), forbidden=forbid.tolist(),
                final_resets=int(np.sum(d['age']==0)), reference=float(ref),
                gain_zero=None if len(forbid) else float(ref-likelihood(d,still)),
                gain_noisy_zero=float(noisy(prediction)-noisy(still)),
                gain_skip_last=float(ref-likelihood(d,prediction-THETA)),
                gain_common_lower=float(ref-max_common),
                gain_L1=float(ref-likelihood(d,(d['age']+d['delay'])*L1)),
                rows=rows)


def count_check(records):
    """Exploratory maximum absolute standardized count residual, conditional on settings."""
    cases = {}
    events = {}
    for k,r in records.items():
        p = np.array(r['rows'])[:,-1]
        pmf = np.array([1.])
        for q in p:
            pmf = np.convolve(pmf,[1-q,q])
        mean,sd = float(p.sum()),float(np.sqrt(p@(1-p)))
        z = (r['plus']-mean)/sd
        dist = abs(np.arange(len(p)+1)-mean)/sd
        events[k] = (dist,pmf)
        cases[k] = dict(mean=mean,sd=sd,z=z,
                        tail=float(pmf[dist>=abs(z)-1.e-10].sum()))
    maximum = max(abs(t['z']) for t in cases.values())
    no_hit = [p[d<maximum-1.e-10].sum() for d,p in events.values()]
    return dict(cases=cases,maximum=maximum,tail=float(1-np.prod(no_hit)))


def collect():
    records = {k:receipt(k,read(k)) for k in KEYS}
    return dict(columns=['home','last_reset','seal','plus','offset','real','imag','p_plus'],
                records=records, counts=count_check(records))


if __name__=='__main__':
    print(json.dumps(collect(), separators=(',',':'),allow_nan=False).replace('],[','],\n['))
