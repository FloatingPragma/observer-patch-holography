"""Conditional identifiability for each admitted Loom gain sequence.

Integer enclosures at one analytic test argument. No inferred instrument
reading at that argument, and no assumption that a zero contrast is legal.
"""
from math import factorial
import json

import numpy as np

from .phase_witness import geometry
from .latency import packet
from .law import HERE, BOOKINGS

BITS = 576
Q = 1 << BITS
N = 100


def trig(x,k):
    """Midpoints for cos and sin of x/(kQ) and a complex error in Q units."""
    if factorial(N+1)*8**(N+1) <= Q:
        raise ArithmeticError('Taylor remainder')
    n = max(0,abs(x).bit_length()-BITS+3)
    a = x//(k << n)
    if 8*abs(a)>Q or k<1:
        raise ArithmeticError('angle range')
    c,s,u = Q,0,Q
    for j in range(1,N+1):
        u = u*a//(Q*j)
        v = -u if (j//2)%2 else u
        if j%2:
            s += v
        else:
            c += v
    radius = 2+N*(N+1)//2
    for _ in range(n):
        if radius>=Q:
            raise ArithmeticError('argument reduction error')
        c,s = (c*c-s*s)//Q,2*s*c//Q
        radius = 3*radius+2
    return c,s,radius


def corner(x):
    a,b,e = trig(x,3)
    c,d,f = trig(x,2)
    return b+d,(2*a+3*c)//6,e+f+1


def minor(x,y,e):
    i = max(range(len(x)),key=lambda i:abs(x[i]))
    vals = [abs(x[i]*v-y[i]*u) for u,v in zip(x,y,strict=True)]
    j = max(range(len(x)),key=vals.__getitem__)
    err = e*(abs(x[i])+abs(x[j])+abs(y[i])+abs(y[j])+2*e)
    if vals[j]<=err:
        raise ArithmeticError('rank uncertified')
    return [i,j], (vals[j]//max(err,1)).bit_length()-1


def path(j,B,*,directions=None,quiet=False):
    C,rows,size = geometry(B)
    if not np.array_equal(j,j.astype(int)):
        raise ValueError('need ordered integer transfers')
    source = j.astype(int)@C
    # Rows are the central angle and its derivatives in two contrast directions.
    if directions is None:
        directions = (0,len(C)//2)
    current = [[0]*C.shape[1]]+[[int(a)*Q for a in C[i]] for i in directions]
    last = current
    err = previous = scalar = before = 0
    def apply(w):
        return [6*sum(v*w[k] for k,v in row)//225 for row in rows]
    for t,gain in enumerate(source):
        val,slack,sine_err = zip(*(corner(x) for x in current[0]),strict=True)
        force = [apply(val)]
        maximum = max(abs(u) for col in current[1:] for u in col)
        # |psi'| <= 1, |psi''| <= 1. Round the derivative product once.
        err0 = max(sine_err)+scalar
        next_scalar = 2*scalar+before+2+(6*size*err0+224)//225
        err1 = 1+err+(maximum*err0+Q-1)//Q
        for col in current[1:]:
            force.append(apply([v*u//Q for v,u in zip(slack,col,strict=True)]))
        ferr = 1+(6*size*err1+224)//225
        next_error = 2*err+previous+ferr+1
        new = [[2*x-y-z for x,y,z in zip(row,old,d,strict=True)]
               for row,old,d in zip(current,last,force,strict=True)]
        new[0] = [x+Q*int(a)//3 for x,a in zip(new[0],gain,strict=True)]
        delta = [[x-y for x,y in zip(new[k],current[k],strict=True)] for k in [1,2]]
        if quiet:
            keep = np.flatnonzero(~np.any(C[j[t]!=0],axis=0)).tolist()
            local = [[col[i] for i in keep] for col in delta]
            pair,rank_bits = minor(*local,next_error+err)
            pair = [keep[i] for i in pair]
        else:
            pair,rank_bits = minor(*delta,next_error+err)
        peak = max(abs(v) for col in force[1:] for v in col)
        if peak<=ferr:
            raise ArithmeticError('force derivative uncertified')
        yield dict(pair=pair,rank_bits=rank_bits,force_bits=(peak//ferr).bit_length()-1),current,delta,force
        before,scalar = scalar,next_scalar
        last,current,previous,err = current,new,err,next_error


def run():
    out = {}
    for l,b in BOOKINGS:
        key = f'L{l}-{b}'
        _,_,_,j,_,_,_,B = packet(key)
        steps = [item for item,*_ in path(j,B)]
        out[key] = dict(writes=len(steps),directions=[0,len(B)//2],
                       min_force_bits=min(s['force_bits'] for s in steps),
                       min_rank_bits=min(s['rank_bits'] for s in steps[:-1]),
                       pairs=[s['pair'] for s in steps[:-1]])
    return out


if __name__=='__main__':
    result = run()
    (HERE/'product_rank.json').write_text(json.dumps(result,indent=2)+'\n')
    for k,r in result.items():
        print(k,r['writes'],r['min_force_bits'],r['min_rank_bits'])
