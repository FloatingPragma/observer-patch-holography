"""Hostile finite two-port checks from law matrices, with no release/reviewer imports.

Run from RER with python -B -m openwave.mamenas_visser.row_04_hostile_audit.scientific.matched_controls.
The matrices encode complete observer-outcome probabilities for audit; no state
or hidden history is supplied to a detector. No categorical draws are made.
"""
from pathlib import Path
from hashlib import sha256
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

HERE=Path(__file__).resolve().parent
TAU=np.eye(3)/3
SWAP=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
I=np.eye(9)
ROOT=HERE.parents[3]


def donor(edge):
    x,y=law.port_vectors()[0][list(edge)]
    z=x+y;z=z/np.linalg.norm(z)
    return np.outer(z,z)


def marginal(rho):
    x=rho.reshape(3,3,3,3)
    return np.trace(x,axis1=1,axis2=3),np.trace(x,axis1=0,axis2=2)


def native(edge,s):
    one=law.seam_kraus(edge,s)[0][:3,:3]
    return np.kron(one,one)


def orthogonal_exchange(edge,s):
    q=np.eye(3)-donor(edge)
    projector=np.kron(q,q)@(I-SWAP)/2
    angle=3*math.pi*s*s*(s*s-2/3)/8
    return I+(np.exp(1j*angle)-1)*projector


def read_plus(rho):
    return float((1+np.trace(rho@rho).real)/2)


def calculate():
    settings=(0.,math.sqrt(2/3),math.sqrt(2));edges=tuple(e for a,b in law.LABELLING for e in ((a,b),(b,a)))
    donor_error=unitarity=0.
    for edge in edges:
        for s in settings:
            v=orthogonal_exchange(edge,s);u=native(edge,s)
            unitarity=max(unitarity,float(np.max(abs(v.conj().T@v-I))))
            for rho in (np.kron(donor(edge),TAU),np.kron(TAU,donor(edge))):
                before=u@rho@u.conj().T
                after=u@v@rho@v.conj().T@u.conj().T
                donor_error=max(donor_error,float(np.max(abs(before-after))))
    launch=(0,1);rho=np.kron(donor(launch),TAU);service=(0,10);s=math.sqrt(2)
    u=native(service,s);v=orthogonal_exchange(service,s)
    after=u@v@rho@v.conj().T@u.conj().T
    home,near=marginal(after);p=(read_plus(home),read_plus(near))
    assert donor_error<1e-12 and unitarity<1e-12
    assert abs(p[0]-37/48)<1e-12 and abs(p[1]-35/48)<1e-12
    assert max(p)<5/6
    bad_orientations=[]
    for e in ((0,10),(10,0),(0,11),(11,0)):
        state=np.kron(donor(launch),TAU) if e[0]==0 else np.kron(TAU,donor(launch))
        turn=native(e,s);extra=orthogonal_exchange(e,s)
        marg=marginal(turn@extra@state@extra.conj().T@turn.conj().T)
        home_index=0 if e[0]==0 else 1
        hp=read_plus(marg[home_index]);np_=read_plus(marg[1-home_index])
        assert abs(hp-37/48)<1e-12 and abs(np_-35/48)<1e-12
        bad_orientations.append({'service':e,'home_plus':hp,'neighbor_plus':np_})
    # The native pairs turn locally and preserve purity at the launch port.
    nh,nn=marginal(u@rho@u.conj().T)
    assert abs(read_plus(nh)-1)<1e-12 and abs(read_plus(nn)-2/3)<1e-12
    # Full swap keeps a perfectly pure mobile stock but changes its address.
    record_path=ROOT/'model/candidate_laws/mamenas_visser/openwave/row_04/independent_release/records.json'
    record=json.loads(record_path.read_text());mobile=[]
    for lab in record['labs']:
        at_home={str(n):0 for n in (0,1,11,37,150)}
        for flight in lab['flights']:
            src=flight['unsealed_source_edge'][0];position=src
            for n in range(151):
                if str(n) in at_home:at_home[str(n)]+=int(position==src)
                if n<150:
                    slot,_=flight['booked_orientation_and_three_signs'][n];a,b=record['orientations'][slot]
                    if position==a:position=b
                    elif position==b:position=a
        mobile.append({'seed':lab.get('seed'),'sharp_mark_survives_every_flight':True,'home_orientation_counts':at_home,'total_orientations':len(lab['flights'])})
    return {'execution':'Complete finite matrix probabilities and deterministic permutation of saved tapes; no fresh draws and no producer/reviewer imports beyond candidate law.', 'edges':len(edges),'settings':list(settings),'complete_donor_output_residual_max':donor_error,'added_gate_unitarity_residual_max':unitarity,'counterexample':{'launch':launch,'service':service,'active_contrast':s,'home_plus':p[0],'neighbor_plus':p[1],'other10_plus':2/3,'threshold':5/6,'native_home_plus':read_plus(nh),'native_neighbor_plus':read_plus(nn),'first_appointment_probability_lower':1/45,'four_obstructing_orientations':bad_orientations},'full_swap_mobility':mobile,'source_record_sha256':sha256(record_path.read_bytes()).hexdigest()}


if __name__=='__main__':
    result=calculate();print(json.dumps(result,indent=2))
