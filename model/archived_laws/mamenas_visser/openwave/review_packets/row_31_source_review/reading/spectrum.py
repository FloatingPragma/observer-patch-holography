"""A symmetric unitary on separate real radial ports. No prescribed Coulomb profile."""
import math
import numpy as np
from scipy import linalg
from ..bulk_dispersion.bulk import gamma,BETA


def layers(size,angle=BETA):
    return ((0,angle/2),(1,angle),(0,angle/2))


def apply_layer(array, first, angle):
    indices=np.arange(first,len(array)-1,2)
    delta=(np.expm1(1j*angle)/2)*(array[indices]-array[indices+1])
    array[indices]+=delta
    array[indices+1]-=delta


def diagonal(p,hand=-1.):
    phi=hand*gamma(np.sqrt(2)*p)
    phi[[0,-1]]+=BETA/2
    return phi


def sweep(p,hand=-1.):
    phase=np.exp(.5j*diagonal(p,hand))
    matrix=np.diag(phase)
    for start,angle in layers(len(p)):
        apply_layer(matrix,start,angle)
    return phase[:,None]*matrix


def standing(p,hand=-1.,vectors=4):
    u=sweep(p,hand)
    # The palindrome of real-symmetric unitary factors is complex symmetric.
    # Its real and imaginary parts commute. Every phase on this menu is in
    # (-pi/2,pi/2), as checked by positive Re(U); Im(U) then orders the phases.
    real=(u.real+u.real.T)/2
    imag=(u.imag+u.imag.T)/2
    assert np.max(abs(u-u.T))<2e-14
    # Strict Gershgorin positivity verifies branch selection without a fit.
    floor=float(np.min(np.diag(real)-(np.sum(abs(real),axis=1)-abs(np.diag(real)))))
    if floor<=0:floor=float(linalg.eigvalsh(real,subset_by_index=[0,0])[0])
    assert floor>0
    # Only four subdiagonals survive the split step. A real banded reduction
    # avoids repeatedly factoring a dense unitary on every finite station.
    bandwidth=3
    assert np.count_nonzero(np.tril(imag,-bandwidth-1))==0
    band=np.zeros((bandwidth+1,len(p)))
    for d in range(bandwidth+1):band[d,:len(p)-d]=np.diag(imag,-d)
    values,w=linalg.eig_banded(band,lower=True)
    phase=np.arcsin(np.clip(values,-1,1))
    phase=phase[:max(vectors,5)]
    w=w[:,:vectors]
    for k in range(vectors):
        if w[np.argmax(abs(w[:,k])),k]<0:w[:,k]*=-1
    residual=max(np.linalg.norm(u@w-w*np.exp(1j*phase[:vectors]),axis=0)) if vectors else 0.
    assert residual<2e-11
    return phase,w,floor,residual


def quantities(energy):
    a,b,c,d=map(float,energy[:4])
    return {
        "bindings_relative_to_ground":[b/a,c/a,d/a],
        "transition_13_over_12":(c-a)/(b-a),
        "transition_23_over_12":(c-b)/(b-a),
        "transition_14_over_12":(d-a)/(b-a),
    }


def radial(w):
    count=[]
    for x in w.T:
        sign=np.sign(x[abs(x)>max(abs(x))*1e-7])
        count.append({"nodes":int(np.count_nonzero(sign[1:]!=sign[:-1])),
                      "mean_radius":float(np.arange(1,len(x)+1)@x**2),
                      "peak_radius":1+int(np.argmax(x*x))})
    return count
