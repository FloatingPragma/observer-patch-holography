"""Independent finite cell audit from INPUT.json; no model/reviewer imports.

D_p=diag(hat(v_p/2),hat(w_p/2)); H=is(Da+Db)/2+s²i[Da,Db]/2.
W=exp(i theta H). Retained sign branches are (I ± SWAP)/2 followed
by the actual product service. Q=q0 P0+q1 P1 assigns equal charges to
same-sector circular conjugates. These facts supply no radiation vertex.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

HERE=Path(__file__).resolve().parent


def hat(v):
    x,y,z=v
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])


def compute(data,mutation=None):
    vec=np.array(data['port_vectors'])
    theta=data['theta']
    p=[np.diag([1.,1,1,0,0,0]),np.diag([0.,0,0,1,1,1])]
    d=[block_diag(hat(a/2),hat(b/2)) for a,b in zip(*vec,strict=True)]
    def unitary(edge,s):
        a,b=(d[j] for j in edge)
        h=1j*s*(a+b)/2+1j*s*s*(a@b-b@a)/2
        return expm(1j*theta*h)
    def modes(sector):
        a,b=vec[sector,[0,1]]
        n=(a+b)/4+math.sqrt(2)*np.cross(a,b)/8;n/=np.linalg.norm(n)
        x=(a-b)/np.linalg.norm(a-b);y=np.cross(n,x)
        return np.column_stack([(x-1j*y)/math.sqrt(2),n,(x+1j*y)/math.sqrt(2)])
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    number=np.kron(p[1],np.eye(6))+np.kron(np.eye(6),p[1])
    max_comm=0.;tested=0
    for a,b in data['edges']:
        for edge in ((a,b),(b,a)):
            for s in (0.,.5,math.sqrt(2)):
                w=unitary(edge,s)
                for sign in (1,-1):
                    for left in p:
                        for right in p:
                            k=np.kron(w@left,w@right)@(np.eye(36)+sign*swap)/2
                            max_comm=max(max_comm,float(np.max(abs(number@k-k@number))))
                            tested+=1
    phi=np.eye(3).ravel()/math.sqrt(3)
    fidelities=[];admissions=[];max_drift=0.
    for sector in (0,1):
        m=modes(sector);raw=np.outer(m[:,2],m[:,0])
        sl=slice(3*sector,3*sector+3)
        for sign in (1,-1):
            a=(raw+sign*raw.T)/2
            u=unitary((0,1),0 if sign==1 else math.sqrt(2))[sl,sl]
            a=u@a@u.T
            rho=np.outer(a.ravel(),a.ravel().conj())
            if mutation=='erase':rho=np.eye(9)*np.trace(rho)/9
            admission=float(np.trace(rho).real)
            admissions.append(admission)
            fidelities.append(float(np.vdot(phi,rho@phi).real/admission))
        for column,initial in ((0,-1),(2,1)):
            v=m[:,column]
            for a,b in data['edges']:
                if 0 not in (a,b):continue
                for edge in ((a,b),(b,a)):
                    for s in (0.,.5,math.sqrt(2)):
                        u=unitary(edge,s)[sl,sl]
                        probs=abs(m.conj().T@u@v)**2
                        max_drift=max(max_drift,float(abs(probs[2]-probs[0]-initial)))
    if max_comm>2e-12 or tested!=1440:raise ValueError('inventory identity failed')
    if max(abs(x-.5) for x in admissions)>2e-12:raise ValueError('wrong admission law')
    if max(abs(x-y) for x,y in zip(fidelities,[2/3,0,2/3,0],strict=True))>2e-12:
        raise ValueError('retained-pair witness changed')
    if not .36<max_drift<.37:raise ValueError('the signed-polarization charge audit changed')
    # Tensoring the complete source with a radiation vacuum preserves every
    # source reading and gives zero outgoing energy. It is a countermodel to
    # the proposed implication, not a native experimental radiation-null claim.
    return {'verdict':'HOLD','oriented_branch_matrices':tested,
        'max_inventory_commutator':max_comm,'retained_sign_admissions':admissions,
        'conditional_singlet_fidelities':fidelities,
        'same_sector_conjugates_equal_for_every_Q_q0P0_q1P1':True,
        'largest_signed_polarization_charge_drift':max_drift,
        'source_only_completion_radiation_energy':0.,
        'unclosed_primary_clause':'Same-pair conversion into an outgoing energy-carrying disturbance.'}


def canonical(x):
    if isinstance(x,dict):return {k:canonical(v) for k,v in x.items()}
    if isinstance(x,list):return [canonical(v) for v in x]
    if isinstance(x,float):return round(x,12) or 0.
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    modes=p.add_mutually_exclusive_group();modes.add_argument('--check',action='store_true');modes.add_argument('--record',action='store_true')
    p.add_argument('--require-full',action='store_true');p.add_argument('--mutate',choices=['erase'])
    args=p.parse_args()
    try:result=canonical(compute(json.loads((HERE/'INPUT.json').read_text()),args.mutate))
    except (ValueError,ArithmeticError) as e:raise SystemExit(str(e)) from e
    text=json.dumps(result,indent=2,ensure_ascii=False)+'\n'
    if args.record:(HERE/'headline_results.json').write_text(text)
    elif args.check:
        if text!=(HERE/'headline_results.json').read_text():raise SystemExit('headline results changed')
        print('OW-08: finite source audit reproduced; full criterion HOLD')
    else:print(text,end='')
    if args.require_full:raise SystemExit('HOLD: the source-to-radiation implication is unestablished')


if __name__=='__main__':main()
