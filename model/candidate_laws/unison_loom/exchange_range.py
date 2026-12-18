"""Two local responses plus an earlier signal bound a separation in horizon units."""
from collections import defaultdict
from math import sqrt
import json
from scipy.optimize import brentq

from . import rim_chain as ch
from .rim_range import BITS
from .travel import HERE,KEYS


def budget(l,m,model='ordered',factor=1.):
    if min(l,m)<=0:
        raise ValueError('need separated windows')
    a = factor*m/(l+factor*m)
    if model=='geometric':
        return a*(1-a)**(l/m)
    return a


def limit(ld,lc,m,model='ordered',factor=1.):
    a,b = [budget(l,m,model,factor) for l in (ld,lc)]
    return (a+b)/(2+b)


def reading(ld,lc,m):
    a = limit(ld,lc,m)
    b = limit(ld,lc,m,'geometric')
    target = 1/sqrt(BITS)
    required = brentq(lambda f:limit(ld,lc,m,'ordered',f)-target,0.,1.e5)
    return dict(ld=ld,lc=lc,width=m,ordered=a,geometric=b,
                bits=BITS*a*a,exp_bits=BITS*b*b,
                minimum_capacity=1/a**2,required_factor=required)


def records(key):
    info = ch.packet(key)[0]
    book = ch.Visits(key)
    early = list(ch.rr.delayed(info,book))
    same = ch.links(ch.immediate(info,book),0)
    later = ch.links(ch.rim_pairs.extended(info,book),1)
    return early,same,later


def collect(early,events,width):
    by = defaultdict(list)
    for e in ch.distinct(events):
        by[e['a'],e['b']].append(e)
    out = {}
    for item in sorted(early,key=lambda x:x['w']):
        a,b,w = item['D'],item['C'],item['w']
        outward,back = by[a,b],by[b,a]
        # An early communication starting after D's unresolved comparison.
        first = min((e for e in outward if e['t']>=w),
                    key=lambda e:e['u'],default=None)
        if not first:
            continue
        y = first['u']
        for p in outward:
            for q in back:
                s = min(p['t'],q['t'])
                t = max(p['u'],q['u'])
                if s<=y or t-s>width:
                    continue
                bound = limit(s-w,s-y,t-s)
                if (a,b) not in out or bound<out[a,b]['ordered']:
                    out[a,b] = dict(early=item,first=first,send=p,returning=q,
                                    **reading(s-w,s-y,t-s))
    return sorted(out.values(),key=lambda v:v['ordered'])


def run():
    table = {}
    for k in KEYS:
        early,same,later = records(k)
        table[k] = {}
        for name,allrows,m in [('single',same,1),('both',same+later,2)]:
            rows = collect(early,allrows,m)
            top = rows[0]
            print(k,name,len(rows),sum(x['bits']<1 for x in rows),
                  sum(x['exp_bits']<1 for x in rows),
                  {t:top[t] for t in ('ld','lc','width','bits','exp_bits','required_factor')})
            table[k][name] = rows
    return table


if __name__=='__main__':
    (HERE/'exchange_range.json').write_text(json.dumps(run(),separators=(',',':')).replace('},{','},\n{')+'\n')
