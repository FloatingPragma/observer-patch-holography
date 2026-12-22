"""Measure the full-sign temporal recurrence after the native source contact."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli,signed_error
from ...row_02.acquisition import histogram,projector
from ..native_energy_transfer.__main__ import references

HERE=Path(__file__).resolve().parent
CYCLES={4:(1,5,4,9),10:(1,5,4,2,3,6,10,7,8,9)}
STOPS=(0,1,2,4,8);SHOTS=2**24;LIMIT=8192;SEEDS=(915401,915409)
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)


def cycle_operator(n,arm):
    matrix=np.eye(n,dtype=complex)
    for offset in (1,0):
        for a in range(offset,n,2):
            b=(a+1)%n
            swap=np.eye(n);swap[[a,b]]=swap[[b,a]]
            plus=(np.eye(n)+swap)/2;minus=(np.eye(n)-swap)/2
            local=plus if arm=='native' else plus+.5j*minus if arm=='complex_control' else swap
            matrix=local@matrix
    return matrix


def mode(n,w):
    q=2*math.pi*w/(n//2)
    return np.repeat(np.exp(1j*q*np.arange(n//2)),2)/math.sqrt(n)


def contrast(n,w,arm,stop):
    # Actual source-to-receiver reference coherence is halved, then the
    # unconditional native launch contact averages receiver1 and its neighbor.
    initial=np.zeros(n,complex);initial[:2]=.25
    return np.vdot(mode(n,w),np.linalg.matrix_power(cycle_operator(n,arm),stop)@initial)


def native_branch_audit():
    residual=0.;cross_residual=0.;completeness=0.
    for a,b in law.LABELLING:
        for edge in ((a,b),(b,a)):
            for sector,(m,_) in enumerate(references()[0]):
                g,e=m[:,0],m[:,1]
                vacuum=np.kron(g,g)
                cross=np.outer(np.kron(e,g),vacuum.conj())
                for s in (0.,math.sqrt(2)):
                    ops=law.pair_kraus(law.seam_kraus(edge,s))
                    minus_ops=[k@(np.eye(36)-SWAP)/2 for k in ops]
                    for k in minus_ops:
                        residual=max(residual,float(np.linalg.norm(k@vacuum)),float(np.linalg.norm(k.conj().T@vacuum)))
                    negative=law.channel(minus_ops,cross)
                    cross_residual=max(cross_residual,float(np.max(abs(negative))))
                ops=law.pair_kraus(law.seam_kraus(edge,0.))
                positive=[k@(np.eye(36)+SWAP)/2 for k in ops]
                expected=(np.eye(36)+SWAP)@cross/2
                cross_residual=max(cross_residual,float(np.max(abs(law.channel(positive,cross)-expected))))
                output=law.channel(positive,cross)
                receiving=np.trace(output.reshape(6,6,6,6),axis1=0,axis2=2)
                cross_residual=max(cross_residual,float(np.max(abs(receiving-.5*np.outer(e,g.conj())))))
                all_ops=positive+[k@(np.eye(36)-SWAP)/2 for k in law.pair_kraus(law.seam_kraus(edge,math.sqrt(2)))]
                completeness=max(completeness,float(np.max(abs(sum(k.conj().T@k for k in all_ops)-np.eye(36)))))
    if max(residual,cross_residual,completeness)>2e-12:raise ArithmeticError('full native sign sum or vacuum identity failed')
    for n,cycle in CYCLES.items():
        if len(set(cycle))!=n or 0 in cycle or cycle[0]!=1:raise ArithmeticError('bad receiving cycle')
        for a,b in zip(cycle,cycle[1:]+cycle[:1]):
            if tuple(sorted((a,b))) not in law.LABELLING:raise ArithmeticError('non-native receiving edge')
        for w in range(n//2):
            q=2*math.pi*w/(n//2);lam=(1+math.cos(q))/2;gamma=1/(2*math.sqrt(n))
            for stop in STOPS:
                if abs(contrast(n,w,'native',stop)-gamma*lam**stop)>2e-13:raise ArithmeticError('native mode recurrence failed')
                if abs(contrast(n,w,'exchange_control',stop)-gamma*math.cos(stop*q))>2e-13:raise ArithmeticError('exchange control is not the independent cosine')
    return {'minus_vacuum_max_residual':f'{residual:.6e}','cross_term_max_residual':f'{cross_residual:.6e}',
            'complete_instrument_max_residual':f'{completeness:.6e}','oriented_seams':60,'sectors':2,'negative_booked_contrasts':[0.,math.sqrt(2)]}


def product(a,b):
    values=[x*y for x in a for y in b];return [min(values),max(values)]


def add(a,b):return [a[0]+b[0],a[1]+b[1]]

def scale(a,x):return sorted([x*a[0],x*a[1]])


def square(a):
    return [0. if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a)]


def read(bank):
    a,b=bank['draws'];mean=(a-b)/SHOTS;radius=signed_error(SHOTS,LIMIT)
    return {'mean':mean,'interval_99':[max(-1.,mean-radius),min(1.,mean+radius)]}


def run():
    audit=native_branch_audit();probabilities={};predictions={}
    for n in CYCLES:
        for w in range(n//2):
            for arm in ('native','complex_control','exchange_control'):
                key=f'{n}/{w}/{arm}'
                predictions[key]={str(stop):[float(contrast(n,w,arm,stop).real),float(contrast(n,w,arm,stop).imag)] for stop in STOPS}
                for stop in STOPS:
                    for axis,value in zip(('X','Y'),predictions[key][str(stop)],strict=True):
                        probabilities[f'{key}/{stop}/{axis}']=[(1+value)/2,(1-value)/2]
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed);banks={k:histogram(rng,p,SHOTS) for k,p in probabilities.items()};summary={}
        for n in CYCLES:
            for w in range(n//2):
                for arm in ('native','complex_control','exchange_control'):
                    key=f'{n}/{w}/{arm}';readings={str(t):{a:read(banks[f'{key}/{t}/{a}']) for a in ('X','Y')} for t in STOPS}
                    c0,c1,c2=(readings[str(t)]['X']['interval_99'] for t in (0,1,2))
                    convexity=add(add(c0,c2),scale(c1,-2))
                    polynomial=add(add(product(c0,c2),scale(square(c1),-2)),square(c0))
                    sum_neighbors=add(c0,c2)
                    minimum_sum=0. if sum_neighbors[0]<=0<=sum_neighbors[1] else min(abs(x) for x in sum_neighbors)
                    recurrence_gap=minimum_sum-2*max(abs(x) for x in c1)
                    if arm=='native' and w and not(recurrence_gap>0 and polynomial[0]>0):raise ArithmeticError('native real-frequency premise not rejected')
                    if arm=='exchange_control' and not polynomial[0]<0<polynomial[1]:raise ArithmeticError('unitary exchange sensitivity failed')
                    if arm=='complex_control' and w and readings['1']['Y']['interval_99'][0]<=0:raise ArithmeticError('Y-phase sensitivity failed')
                    summary[key]={'readings':readings,'C0_plus_C2_minus_2C1_interval_99':convexity,'cosine_polynomial_interval_99':polynomial,'absolute_temporal_recurrence_gap_lower_99':recurrence_gap}
        labs.append({'seed':seed,'complete_final_binary_banks':banks,'summary':summary})
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',Path(law.__file__),HERE.parent/'native_energy_transfer/__main__.py']
    return {'schema':'oph.mv.same_source_full_sign_shell.v1','shots_per_bank':SHOTS,'local_cycle_stops':STOPS,
            'receiving_cycles':{str(n):list(c) for n,c in CYCLES.items()},'source_contact':[0,1],'source_sector':0,
            'all_sign_native_operator_audit':audit,'predicted_XY_by_stop':predictions,'labs':labs,
            'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'execution':'Exact all-sign coherence marginal and seeded draws of a complete binary final POVM; no internal public-tape acquisition is represented.',
            'result':'The actual emitted quantum code fails the real-frequency temporal recurrence on these native receiving cycles at every nonzero winding, even after summing every public sign.',
            'scope':'Rejects this phase-shell premise on this source, clock and controller; establishes no light mass and excludes no other native collective source or controller.'}


if __name__=='__main__':run_cli(__file__,run)
