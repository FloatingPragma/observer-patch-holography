"""Standalone equation replay; no research producer or candidate imports."""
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
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])


def replay():
    data=json.loads((HERE/'INPUT.json').read_text())
    records=json.loads((HERE/'results.json').read_text())
    assert data['law_sha256']==records['law_sha256']
    a,b=data['edge']; theta=data['theta']
    ds=[block_diag(*(hat(np.array(vectors[p])/2) for vectors in data['vectors'])) for p in (a,b)]
    gamma=(ds[0]+ds[1])/2
    delta=.5j*(ds[0]@ds[1]-ds[1]@ds[0])
    w=expm(1j*theta*(1j*math.sqrt(2)*gamma+2*delta))
    sectors=[np.diag([1.]*3+[0.]*3),np.diag([0.]*3+[1.]*3)]
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    refs=[]; energy=np.zeros((6,6),complex)
    for sector,vectors in enumerate(data['vectors']):
        va,vb=np.array(vectors)[[a,b]]
        n=(va+vb)/4+math.sqrt(2)*np.cross(va,vb)/8
        n/=np.linalg.norm(n); x=(va-vb)/np.linalg.norm(va-vb); y=np.cross(n,x)
        m=np.column_stack(((x-1j*y)/math.sqrt(2),n,(x+1j*y)/math.sqrt(2)))
        m=np.pad(m,((3*sector,3*(1-sector)),(0,0)))
        diagonal=m.conj().T@w@m
        assert np.max(abs(diagonal-np.diag(np.diag(diagonal))))<1e-12
        frequencies=-np.angle(np.diag(diagonal)); order=np.argsort(frequencies)
        m=m[:,order]; levels=frequencies[order]-min(frequencies)
        energy+=m@np.diag(levels)@m.conj().T
        refs.append((m,levels))
    operators=[]
    for sign in (1,-1):
        unitary=np.eye(6) if sign==1 else w
        operators.extend(np.kron(unitary@pi,unitary@pj)@(np.eye(36)+sign*swap)/2
                         for pi in sectors for pj in sectors)
    assert np.max(abs(sum(k.conj().T@k for k in operators)-np.eye(36)))<2e-12
    for meter in (energy,sectors[1]):
        total=np.kron(meter,np.eye(6))+np.kron(np.eye(6),meter)
        assert max(np.max(abs(total@k-k@total)) for k in operators)<2e-12
    residual=0.; summaries=[]
    for sector,(m,levels) in enumerate(refs):
        assert abs(levels[1]-records['summary'][str(sector)]['native_clock_gap'])<1e-11
        effects=[np.outer(m[:,i],m[:,i].conj()) for i in range(3)]+[sectors[1-sector]]
        for population in (0.,.25,1.):
            for arm in ('retained','ordinary','turn_disabled','dephased'):
                v=np.kron(math.sqrt(1-population)*m[:,0]+math.sqrt(population)*m[:,1],m[:,0])
                rho=np.outer(v,v.conj())
                if arm=='dephased':
                    g=np.kron(m[:,0],m[:,0]); e=np.kron(m[:,1],m[:,0])
                    rho=(1-population)*np.outer(g,g.conj())+population*np.outer(e,e.conj())
                probabilities=np.zeros((2,4,4))
                for sign_index,sign in enumerate((1,-1)):
                    unitary=w if sign==-1 and arm!='turn_disabled' else np.eye(6)
                    sign_projection=(np.eye(36)+sign*swap)/2
                    density=np.zeros((36,36),complex)
                    for pi in sectors:
                        for pj in sectors:
                            k=np.kron(unitary@pi,unitary@pj)
                            if arm!='ordinary': k=k@sign_projection
                            density+=k@rho@k.conj().T
                    if arm=='ordinary': density*=1-population/2 if sign==1 else population/2
                    for i,ei in enumerate(effects):
                        for j,ej in enumerate(effects):
                            probabilities[sign_index,i,j]=np.trace(np.kron(ei,ej)@density).real
                assert abs(probabilities.sum()-1)<1e-12
                expected=0. if arm=='ordinary' else population/2
                assert abs(probabilities[:,0,1].sum()-expected)<1e-12
                aa_minus=population*(1-population) if arm=='dephased' else 0.
                full=np.array([1-aa_minus,aa_minus])[:,None,None,None]*probabilities[None,:,:,:]
                key=f'{sector}_{population}_{arm}'
                for lab in records['labs']:
                    bank=lab['complete_sign_source_receiver_banks'][key]
                    residual=max(residual,float(np.max(abs(probabilities-np.array(bank['probability'])))),
                                 float(np.max(abs(full-np.array(bank['aa_by_ab_by_source_receiver']['probability'])))))
                    counts=np.asarray(bank['aa_by_ab_by_source_receiver']['draws'])
                    assert counts.sum()==2**22
                    assert np.array_equal(counts.sum(0),np.array(bank['draws']))
                    s=lab['summary'][key]
                    assert counts[:,:,0,1].sum()==s['source_ground_receiver_excited']
                    low,high=s['joint_probability_interval_99']
                    assert low<=expected<=high
        for lab in records['labs']:
            read=lab['gap_calibrations'][sector]
            assert read['positive_gap_interval_99'][0]<levels[1]<read['positive_gap_interval_99'][1]
            for name,trig in (('X',math.cos(levels[1])),('Y',-math.sin(levels[1]))):
                predicted=np.array([(1+trig)/2,(1-trig)/2,0.])
                residual=max(residual,float(np.max(abs(predicted-read['banks'][name]['probability']))))
        summaries.append({'sector':sector,'clock_gap':float(levels[1]),'hot_joint_probability':.5})
    assert residual<2e-12
    return {'verdict':'VERIFIED_SCOPED_ANTECEDENT','full_OW09':'HOLD',
            'max_probability_residual':residual,'records_sha256':hashlib.sha256((HERE/'results.json').read_bytes()).hexdigest(),
            'sectors':summaries,
            'remaining':'Same-excitation physical charge-meter attachment and light-mass implication.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--require-full',action='store_true')
    args=parser.parse_args()
    print(json.dumps(replay(),indent=2))
    if args.require_full: raise SystemExit(1)
