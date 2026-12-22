"""Spin-one exclusion in the candidate's common real-vector chart on the actual six faces."""
import math
import numpy as np

from . import apparatus as a
from .detectors import one_sided_up
from .timing import complete_draw


def triples(axis):
    # The native frame code is the real SO(3) vector triplet. Its three generators
    # are Hermitian i times the cross-product matrices, with eigenvalues -1,0,1.
    h=1j*a.law.hat(a.I[axis])
    values,frame=np.linalg.eigh(h)
    np.testing.assert_allclose(values,[-1,0,1],atol=2e-14)
    return np.kron(frame,np.kron(frame,frame))


def color_bins(rho,axis):
    u=triples(axis)
    p=np.diag(u.conj().T@rho@u).real.copy()
    p=np.maximum(p,0);p[p<1e-17]=0
    return p/p.sum()


def acquire(station,cohort,rays):
    rng=a.random(station,"total spin disposition")
    pure=np.outer(a.D.ravel(),a.D.ravel())
    planted=np.kron(a.I.ravel()/math.sqrt(3),a.I[2])
    pstate=np.outer(planted,planted)
    output={}
    magnetic=np.array([i+j+k-3 for i in range(3) for j in range(3) for k in range(3)])
    for label,stocks in (("original_parent",[(a.SHOTS,pure)]),
                          ("actual_first_daughters",[(n,rays[key]) for key,n in zip(cohort["keys"],cohort["first_hits_by_key"],strict=True)]),
                          ("planted_spin_one_daughter",[(a.SHOTS,pstate)])):
        bins=np.zeros((3,6,27),dtype=int);total=np.zeros((3,7),dtype=int)
        for n,rho in stocks:
            per=complete_draw(rng,n,[1,1,1])
            for axis,size in enumerate(per):
                for f in range(6):
                    prob=color_bins(rho if f==2 else pure,axis)
                    bc=complete_draw(rng,size,prob);bins[axis,f]+=bc
                    if f==2:
                        for k in range(-3,4):total[axis,k+3]+=bc[magnetic==k].sum()
                    elif int(bc[magnetic!=0].sum()):
                        raise ArithmeticError("a spectator has nonzero spin projection; record joint total directly")
        upper=0.;nc=[]
        for row in total:
            nz=int(row.sum()-row[3]);nc.append(nz);upper+=one_sided_up(nz,int(row.sum()))
        output[label]={"six_faces_by_axis_and_ordered_27_triplet_tags":bins.tolist(),
                       "total_M_minus3_through_plus3":total.tolist(),"nonzero_M_xyz":nc,
                       "upper_spin_one_population_99":a.rd(min(1.,upper/2))}
    return {"original_start_cohort":cohort,"triplet_chart_spin":"total spin of a common real-vector rotation imposed on all 18 qutrits",
            "sources":output}
