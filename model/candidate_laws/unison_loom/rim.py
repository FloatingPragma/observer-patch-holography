"""A conditional exterior detector on the same histories as the four-seat test."""
import json

import numpy as np
from scipy.special import ndtr, log_ndtr

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_weave.gate import rows, outside
from ..unison_weave.continuity import endpoints
from .law import BOOKINGS, HERE
from .reader import replay, S
from .score import WINDOW

Q0, V0, GAIN = .5, (3/4)**2, .5


def response(v, power=1):
    """Moment of exp(-s |b|²/2) with complex Gaussian read noise."""
    return np.exp(-2*S*power*(1-v)/(1+power))/(1+power)


H0 = response(V0)
OFFSET = H0*(1-S*V0)
SLOPE = GAIN*S*H0
REFERENCE = Q0*V0*S*H0


def threshold(f, h):
    return .5+GAIN*(f*(h-OFFSET)-REFERENCE)


def sample(key):
    info,tape,signs,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_text())[key]['receipts']:
        raise ValueError('different delivery')
    panel = list(rows(info['partners']))
    slots,_ = endpoints(info)
    faces = info['faces']
    degree = np.bincount(np.ravel(faces))
    start = np.array(info['initial_loads'])
    words = sphere._codes(info).reshape(len(faces),info['passes'],3)
    delta = (tape['lo']-tape['hi'])[:WINDOW]/2
    forecast = replay(info,dict(lo=delta, hi=-delta),signs!=0,stop=WINDOW)
    data = []
    skipped = [0,0]
    for t in range(len(delta)):
        prev = tape['close'][t-1] if t else 0.
        one = (tape['lo'][t]-prev)*np.sqrt(S/(6 if t else 2))
        eps = ((tape['lo'][t]+tape['hi'][t])/2-prev)*np.sqrt(S/(2 if t else 1))
        seen = set()
        for c,a,b,d in panel:
            if start[c]!=1 or start[d]!=1 or (start[a]==1)==(start[b]==1):
                continue
            corner, = set(faces[a])-set(faces[b])
            if degree[corner]!=6:
                skipped[0] += 1
                continue
            if corner in seen:
                skipped[1] += 1
                continue
            seen.add(corner)
            ab,ac,bd = slots[a,0],slots[c,0],slots[d,0]
            if len({ab,ac,bd})!=3 or b<a:
                raise ValueError('wrong row')
            charge = int(start[a])+int(start[b])-2
            # This score uses only A's side of the AB comparator.
            predictor = charge*one[ab]
            # D supplies the target by the first local receipt.
            f = int(outside(words[d,t,0])==0)
            if f != (charge*delta[t,ab]>0):
                raise ValueError('inconsistent split')
            raw = tape['rate'][t,corner,2:]
            # Analysis only. No inferred radius is used by the flag reader.
            means = forecast['loop'][t,corner,2:]
            v = 1-np.dot(means,means)/4
            h = np.exp(-S*np.dot(raw,raw)/2)
            uniform = 2*ndtr(abs(eps[ac]))-1
            bits = 2*int(eps[ac]>0)+int(eps[bd]>0)
            flag = int(uniform<threshold(f,h))
            data.append((t+1,c,a,b,d,corner,predictor,f,v,h,uniform,bits,flag))
        start = words[:,t,2]//3 % 3
    return dict(events=data,nonhex=skipped[0],duplicates=skipped[1])


def panel(data):
    table = np.array([v for d in data for v in d['events']])
    time,_,_,_,_,_,x,f,v,h,u,bits,flag = table.T
    q = ndtr(x)
    s = (2*f-1)*x
    mean = response(v)
    noise = response(v,2)-mean**2
    admitted = f==1

    def linear_test(y, nominal, rival, var):
        # Signed moment test. Conditional errors are independent and bounded.
        w = (nominal-rival)/var
        total = np.sum((nominal-rival)*w)
        return dict(slope=float(w@(y-rival)/total),se=float(1/np.sqrt(total)))

    def scores(mask):
        return dict(n=int(mask.sum()),outer=int(f[mask].sum()),forecast=float(q[mask].sum()),
                    over_half=float(np.sum(log_ndtr(s[mask])+np.log(2))),
                    over_reverse=float(np.sum(log_ndtr(s[mask])-log_ndtr(-s[mask]))))
    p = threshold(f,mean)
    flat = threshold(f,H0)
    reverse = threshold(f,response(1-v))
    def score(alt):
        return float(np.sum(np.where(flag==1,np.log(p/alt),np.log((1-p)/(1-alt)))))
    return dict(gate=scores(np.ones(len(v),bool)), opening=scores(time==1),
                later=scores(time>1), q_range=[q.min(),q.max()],
                v_range=[v.min(),v.max()],
                outer_vs_reference=linear_test(h[admitted],mean[admitted],H0,noise[admitted]),
                outer_vs_reversed=linear_test(h[admitted],mean[admitted],response(1-v[admitted]),noise[admitted]),
                flags=int(flag.sum()), forecast_given_splits=float(p.sum()),
                conditional_se=float(np.sqrt(np.sum(p*(1-p)))),
                blank_or_answer=np.bincount(np.where(flag==1,0,bits+1).astype(int),minlength=5).tolist(),
                joint=np.bincount((4*flag+bits).astype(int),minlength=8).tolist(),
                flag_nats_reference=score(flat),flag_nats_reversed=score(reverse),
                flag_nats_half=score(.5))


def run():
    data = {f'L{l}-{s}':sample(f'L{l}-{s}') for l,s in BOOKINGS}
    book = json.loads((HERE/'manifest.json').read_text())
    omit = max(data,key=lambda k:book[k]['writes'])
    report = dict(counts={k:[len(d['events']),d['nonhex'],d['duplicates']] for k,d in data.items()},
                  omit=omit, offset=OFFSET, slope=SLOPE)
    for name,l in [('L1',1),('L2',2),('shorter',2)]:
        report[name] = panel([d for k,d in data.items() if k.startswith(f'L{l}-')
                              and (name!='shorter' or k!=omit)])
    return report


if __name__=='__main__':
    out=run()
    (HERE/'rim.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out['counts'],out['slope'])
    for key in ('L2','shorter'):
        print(key,out[key])
