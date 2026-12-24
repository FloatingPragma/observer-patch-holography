"""Integer enclosures at zero first contrast certify nonidentity, never a preparation."""
import json
from math import factorial

import numpy as np

from .latency import packet
from .remote_trips import HERE

BITS = 256
UNIT = 1<<BITS
TERMS = 64


def sine(x,den):
    """Enclose sin(x/(UNIT*den)) by a midpoint and an absolute error, units 2^-BITS."""
    if den<=0 or factorial(TERMS+1)<=UNIT:
        raise ValueError('invalid Taylor bound')
    n = max(0,abs(x).bit_length()-BITS)
    a = x//(den<<n)
    if abs(a)>UNIT:
        raise ArithmeticError('argument reduction')
    # Powers with factorial already included. One unit of error per multiplication.
    c,s,term = UNIT,0,UNIT
    for k in range(1,TERMS+1):
        term = term*a//(UNIT*k)
        signed = -term if (k//2)%2 else term
        if k%2:
            s += signed
        else:
            c += signed
    # Sum of rounding errors, argument reduction and Taylor tail in complex norm.
    err = TERMS*(TERMS+1)//2+2
    for _ in range(n):
        if err>UNIT:
            raise ArithmeticError('excessive uncertainty')
        c,s = (c*c-s*s)//UNIT,2*s*c//UNIT
        err = 3*err+2
    return s,err


def geometry(B):
    c = np.sign(B).astype(int)
    deg = abs(c).sum(axis=0)
    if not np.isin(deg,[5,6]).all() or not np.allclose(B,c*(6/deg)):
        raise ValueError('unexpected incidence')
    L = (c.T@c)*(30//deg)
    rows = [[(int(i),int(row[i])) for i in np.flatnonzero(row)] for row in L]
    return c,rows,int(abs(L).sum(axis=1).max())


def central(B,gains):
    """The unwrapped central phase of each loop through the next report."""
    c,rows,size = geometry(B)
    last = q = [0]*len(rows)
    prev = err = 0
    yield q,err
    if not np.array_equal(gains,gains.astype(int)):
        raise ValueError('need integer transfers')
    for forcing in gains.astype(int)@c:
        u = []
        worst = 0
        for x in q:
            a,e = sine(x,3)
            b,f = sine(x,2)
            u.append(a+b)
            worst = max(worst,e+f)
        new = []
        for i,row in enumerate(rows):
            field = sum(v*u[k] for k,v in row)
            step = (75*UNIT*int(forcing[i])-6*field)//225
            new.append(2*q[i]-last[i]+step)
        last,q = q,new
        prev,err = err,2*err+prev+1+(size*(5*err+6*worst)+224)//225
        yield q,err


def compare(B,j,other,corner):
    x = list(central(B,j))[-1]
    y = list(central(B,other))[-1]
    mid = y[0][corner]-x[0][corner]
    err = x[1]+y[1]
    if not err<abs(mid)<UNIT-err:
        raise ArithmeticError('phase difference not certified')
    return dict(unit_bits=BITS,midpoint=str(mid),error=str(err),
                phase=mid/UNIT,radius=err/UNIT)


def strict(data):
    for key,p in data.items():
        for row in p['rows']:
            for case in row['cases']:
                if case['opening']>=3:
                    yield key,row,case


def late_change(j,t,e,bit):
    other = j.copy()
    other[t-1:t+1,e] += (1-2*int(bit))*np.array([1,-1])
    return other


def proof(key,row,case):
    info,tape,_,j,_,_,_,B = packet(key)
    t,e = row['late'],row['seam']
    k = t+case['d']
    bit = tape['lo'][t-1,e]>tape['hi'][t-1,e]
    alt = late_change(j,t,e,bit)
    receipt = compare(B,j[:k],alt[:k],case['corner'])
    return dict(source=row['source'],seam=e,late=t,corner=case['corner'],label=k+1,**receipt)


def run():
    data = json.loads((HERE/'shutter.json').read_bytes())
    return {k:proof(k,r,c) for k,r,c in strict(data)}


if __name__=='__main__':
    out = run()
    (HERE/'phase_witness.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for k,r in out.items():
        print(k,r['phase'],r['radius'])
