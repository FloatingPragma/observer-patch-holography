"""Can a single complex trace identify both local action weights?"""
import json
import numpy as np
from flint import arb, arb_mat, ctx

from . import local_rate_rank as proof
from .local_rate import HERE,BOOKINGS


def certify(m,V,deriv):
    mat = proof.matrix(m,V,deriv)
    F = m.corners
    seam = int(np.flatnonzero((m.pair==0).any(1))[0])
    E = [arb(0) for _ in range(2*F)]
    # d log det_3 of the new link = i times the projected closing
    # derivative / 3, for a change of the kick weight only.
    for j,x in deriv[seam].items():
        if j<F:
            a = proof.adj(V[seam])*x
            E[j] = 3*sum(a[k,k].imag for k in range(3))
    for f,ids,_,steps in proof.rings(m,V):
        W = proof.support.eye(5)
        for step in steps:
            W = step*W
        z = W[3,3]+W[4,4]
        if not abs(z)>0 or (f==0 and not abs(z.imag)>0):
            raise ArithmeticError('singular phase')
    T,D = [],[]
    for k,row in enumerate(mat.tolist()):
        r = [arb(0) for _ in range(F)]
        for e,x in enumerate(row[F:]):
            if x!=0:
                for j in deriv[e]:
                    if j<F:
                        r[j] += x/2
        (T if k%4<2 else D).append(row[:F]+r)
    D[0] = E
    T,D = arb_mat(T),arb_mat(D)
    A,B = T.det(),D.det()
    if not (abs(A)>0 and abs(B)>0):
        raise ArithmeticError((A,B))
    rhs = arb_mat([[int(i==0)] for i in range(2*F)])
    x = D.solve(rhs)
    rate = (x[0,0]+x[F,0])/2
    if not abs(rate)>0:
        raise ArithmeticError('no clock contrast')
    return dict(seam=seam,triplet=A.str(12),anchored=B.str(12),period=rate.str(12))


def series(key):
    with ctx.workprec(proof.BITS):
        m,U,E,gains = proof.initial(key)
        rows = []
        for t in range(3):
            U,E,D = proof.turn(m,U,E,gains[t])
            rows.append(certify(m,U,D))
            print(key,t+1,rows[-1]['period'],flush=True)
        return rows


if __name__=='__main__':
    doc = {f'L{l}-{s}':series(f'L{l}-{s}') for l,s in BOOKINGS}
    (HERE/'local_rate_trace.json').write_text(json.dumps(doc,indent=2)+'\n')
