"""One increment of the calibrated Loom action with independent local weights."""
import numpy as np

from . import reader, connection as cn, product_replay as pr
from .law import HERE,BOOKINGS


def parts(mesh,U):
    """Separate right gradient terms and their cyclic trace factors."""
    for fs,ids,rev in mesh.rings:
        v = U[ids]
        v[rev] = reader.adjoint(v[rev])
        m = ids.shape[1]
        pre = [np.eye(5)]
        for k in range(m):
            pre.append(v[:,k]@pre[-1])
        suffix = np.eye(5)
        factors = np.empty_like(v)
        for k in reversed(range(m)):
            rest = pre[k]@suffix
            factors[:,k] = np.where(rev[:,k,None,None],-v[:,k]@rest,rest@v[:,k])
            suffix = suffix@v[:,k]
        yield fs,ids,rev,pre[-1],factors


def project(v):
    w = (v-reader.adjoint(v))/2
    return w-w.trace(axis1=-2,axis2=-1)[...,None,None]*np.eye(5)/5


def rates(mesh,U,E,gain,b,d):
    total = np.zeros_like(U)
    loops = np.empty((mesh.corners,5,5),complex)
    for fs,ids,_,loop,V in parts(mesh,U):
        loops[fs] = loop
        np.add.at(total,ids,V*(6/ids.shape[1])*b[fs,None,None,None])
    Q = E+gain[:,None,None]*cn.Y-project(total)/3
    return U@reader.drift(Q*d[:,None,None]),Q,cn.channels(loops)


def experiment(key,write):
    src,_ = pr.record(key,write)
    m = reader.layout(src.info)
    U = reader.pulses(pr.ports.H[m.port],src.first)
    E = np.zeros_like(U)
    for j in src.gain[:write-1]:
        E += cn.Y*j[:,None,None]-reader.loops_and_gradient(m,U)[1]/3
        U = U@reader.drift(E)
    return m,U,E,src.gain[write-1]


def right_derivative(A,V):
    # exp(-A) D exp_A(V) in the eigenbasis, using sin(x)/x at zero.
    t,B = np.linalg.eigh(-1j*A)
    delta = t[:,None,:]-t[:,:,None]
    factor = np.exp(.5j*delta)*np.sinc(delta/(2*np.pi))
    H = reader.adjoint(B)
    return B@((H@V@B)*factor)@H


def jacobian(m,U,E,gain):
    """Derivative of closing electricity and next ring means in b,d at one."""
    F,L = m.corners,len(U)
    B = np.zeros((L,2,5,5),complex)
    edges = np.full((L,2),-1,int)
    for fs,ids,_,_,V in parts(m,U):
        g = project(V)*(-2/ids.shape[1])
        for f,e,vec in zip(fs,ids,g,strict=True):
            col = (edges[e,0]>=0).astype(int)
            edges[e,col] = f
            B[e,col] = vec
    if np.min(edges)<0:
        raise ArithmeticError('open ring')
    Q = E+gain[:,None,None]*cn.Y+B.sum(1)
    out = U@reader.drift(Q)
    J = np.zeros((L,F+L))
    K = np.zeros((F,4,F+L))
    X = [right_derivative(Q/3,B[:,i]/3) for i in range(2)]+[Q/3]
    for i in range(2):
        J[np.arange(L),edges[:,i]] = cn.central(B[:,i])
    cols = [edges[:,0],edges[:,1],np.arange(L)+F]
    for fs,ids,_,_,V in parts(m,out):
        for x,col in zip(X,cols,strict=True):
            dv = (V@x[ids]).reshape(-1,5,5)
            v = cn.channels(dv)
            np.add.at(K,(np.repeat(fs,ids.shape[1]),slice(None),col[ids].ravel()),v)
    return J,K.reshape(4*F,-1)
