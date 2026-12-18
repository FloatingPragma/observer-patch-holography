"""Enclose a full minor using only the input list of the delivered comparison."""
import json
import numpy as np
from flint import acb, arb, acb_mat, arb_mat, ctx

from . import local_rate as lr, polarity_support as support
from .latency import packet

BITS = 224


def adj(a):
    return a.conjugate().transpose()


def initial(key):
    info,tape,_,gain,*_ = packet(key)
    m = lr.reader.layout(info)
    H = {i:support.generator(i) for i in set(m.port)}
    I = support.eye(5)
    U = []
    for e,p in enumerate(m.port):
        a,b = (arb(float(tape[k][0,e])) for k in ('lo','hi'))
        x = (a-b)/(2*arb(3).sqrt())
        U.append(I+H[p]*acb(0,x.sin())+(H[p]*H[p])*(x.cos()-1))
    return m,U,[acb_mat(5,5) for _ in U],gain


def rings(m,U):
    for faces,edges,rev in m.rings:
        for f,ids,sign in zip(faces,edges,rev,strict=True):
            steps = [adj(U[e]) if r else U[e] for e,r in zip(ids,sign,strict=True)]
            yield int(f),ids,sign,steps


def turn(m,U,E,j):
    I = support.eye(5)
    Y = acb_mat(5,5)
    for i in range(5):
        Y[i,i] = acb(0,1)/3 if i<3 else -acb(0,1)/2
    G = [{} for _ in U]
    for f,ids,sign,steps in rings(m,U):
        for k,e in enumerate(ids):
            start = k+int(sign[k])
            v = I
            for x in steps[start:]+steps[:start]:
                v = x*v
            a = (v-adj(v))*(arb(1 if sign[k] else -1)/len(ids))
            G[e][f] = a-I*(a.trace()/5)
    V,Q,deriv = [],[],[]
    for e,(u,w,g) in enumerate(zip(U,E,G,strict=True)):
        if len(g)!=2:
            raise ValueError('missing adjacent ring')
        w = w+Y*int(j[e])+sum(g.values(),acb_mat(5,5))
        Q.append(w)
        A = w/3
        V.append(u*A.exp())
        d = {f:u*support.frechet(A,a/3) for f,a in g.items()}
        d[m.corners+e] = V[-1]*A
        deriv.append(d)
    return V,Q,deriv


def matrix(m,V,deriv):
    F = m.corners
    mat = arb_mat(4*F,F+len(V))
    for f,ids,sign,steps in rings(m,V):
        left = [support.eye(5)]
        for step in steps:
            left.append(step*left[-1])
        right = support.eye(5)
        for i in reversed(range(len(ids))):
            rest = left[i]*right
            for col,d in deriv[ids[i]].items():
                W = rest*(adj(d) if sign[i] else d)
                a = W[0,0]+W[1,1]+W[2,2]
                b = W[3,3]+W[4,4]
                for k,v in enumerate([a.real,a.imag,b.real,b.imag]):
                    mat[4*f+k,col] += v
            right = right*steps[i]
    return mat


def minor(mat,omit=None):
    M,N = mat.nrows(),mat.ncols()
    if omit is None:
        from scipy.linalg import qr
        arr = np.array([[float(x.mid()) for x in row] for row in mat.tolist()])
        omit = sorted(map(int,qr(arr.T,pivoting=True,mode='r')[1][N:]))
    chosen = [r for r in range(M) if r not in omit]
    if len(chosen)!=N:
        raise ValueError('wrong number of rows')
    rows = mat.tolist()
    sub = arb_mat([rows[i] for i in chosen])
    value = sub.det()
    if not abs(value)>0:
        raise ArithmeticError(value)
    return dict(columns=N,omitted=omit,determinant=value.str(12))


def certify(key,steps=3):
    with ctx.workprec(BITS):
        m,U,E,gains = initial(key)
        out = []
        for t in range(steps):
            U,E,deriv = turn(m,U,E,gains[t])
            result = minor(matrix(m,U,deriv))
            print(key,t+1,result,flush=True)
            out.append(result)
        return out


def run():
    return {f'L{l}-{s}':certify(f'L{l}-{s}') for l,s in lr.BOOKINGS}


if __name__=='__main__':
    path = lr.HERE/'local_rate_rank.json'
    path.write_text(json.dumps(run(),indent=2)+'\n')
