"""Measure native clock-energy emission from a pair of conjugate sources."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read, run_cli, signed_error
from ...row_02.acquisition import analyzers, histogram, projector
from ...row_09.__main__ import frame

HERE=Path(__file__).resolve().parent
EDGES=((0,1),(2,3))
SHOTS=2**22
RAMSEY=2**26
COMPARISONS=32768
SEEDS=(818061,818073)
ARMS=('both','first_only','second_only','cold','ordinary','turn_disabled')


def references(edge,sector):
    sl=slice(3*sector,3*sector+3)
    w=sum(law.seam_kraus(edge,math.sqrt(2)))[sl,sl]
    m=frame(edge,sector)
    diagonal=m.conj().T@w@m
    if np.max(abs(diagonal-np.diag(np.diag(diagonal))))>1e-12:
        raise ArithmeticError('the fixed rays are not calibrated clock modes')
    frequency=-np.angle(np.diag(diagonal)); order=np.argsort(frequency)
    return m[:,order],frequency[order]-min(frequency)


def contact_branches(edge,sector,turn_enabled=True,retained=True,hot=True):
    sl=slice(3*sector,3*sector+3)
    swap=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    out=[]
    for sign in (1,-1):
        s=math.sqrt(2) if sign==-1 and turn_enabled else 0.
        u=law.seam_kraus(edge,s)[sector][sl,sl]
        if retained:k=np.kron(u,u)@(np.eye(9)+sign*swap)/2
        else:k=math.sqrt(.5 if hot else float(sign==1))*np.kron(u,u)
        out.append(k)
    return out


def table(sector,arm):
    refs=[references(edge,sector) for edge in EDGES]
    hot=(arm not in ('second_only','cold'),arm not in ('first_only','cold'))
    initial=np.kron(*[np.kron(m[:,2 if h else 0],m[:,0]) for (m,_),h in zip(refs,hot,strict=True)])
    basis=np.kron(*[np.kron(m,m) for m,_ in refs])
    branches=[contact_branches(edge,sector,arm!='turn_disabled',arm!='ordinary',h)
              for edge,h in zip(EDGES,hot,strict=True)]
    p=np.zeros((2,2,4,4,4,4))
    for i,a in enumerate(branches[0]):
        for j,b in enumerate(branches[1]):
            v=basis.conj().T@np.kron(a,b)@initial
            p[i,j,:3,:3,:3,:3]=abs(v.reshape(3,3,3,3))**2
    if p.min() < -1e-13 or abs(p.sum()-1)>1e-12:
        raise ArithmeticError('the complete paired-emitter record is incomplete')
    return p


def audit():
    ws=[sum(law.seam_kraus(edge,math.sqrt(2))) for edge in EDGES]
    inverse=float(np.max(abs(ws[1]-ws[0].conj().T)))
    v=law.port_vectors()[0]
    geometry=max(float(np.max(abs(v[0]+v[3]))),float(np.max(abs(v[1]+v[2]))))
    energy_residual=complete=conjugate=0.
    charge=np.kron(law.SECTORS[1],np.eye(6))+np.kron(np.eye(6),law.SECTORS[1])
    charge_residual=0.
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    for edge in EDGES:
        h=np.zeros((6,6),complex)
        for b in (0,1):
            m,levels=references(edge,b)
            h[3*b:3*b+3,3*b:3*b+3]=m@np.diag(levels)@m.conj().T
        total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
        ops=[k@(np.eye(36)+sign*swap)/2 for sign in (1,-1)
             for k in law.pair_kraus(law.seam_kraus(edge,0. if sign==1 else math.sqrt(2)))]
        complete=max(complete,float(np.max(abs(sum(k.conj().T@k for k in ops)-np.eye(36)))))
        energy_residual=max(energy_residual,max(float(np.max(abs(total@k-k@total))) for k in ops))
        charge_residual=max(charge_residual,max(float(np.max(abs(charge@k-k@charge))) for k in ops))
    for b in (0,1):
        m,_=references(EDGES[0],b);n,_=references(EDGES[1],b)
        conjugate=max(conjugate,float(np.max(abs(projector(m[:,2].conj())-projector(n[:,2])))))
    if max(inverse,geometry,energy_residual,complete,conjugate,charge_residual)>2e-12:
        raise ArithmeticError('native geometry or the complete clock/charge ledger failed')
    return {'antipodal_coordinate_residual':geometry,'inverse_unitary_residual':inverse,
            'conjugate_high_ray_residual':conjugate,'complete_instrument_residual':complete,
            'max_energy_commutator':energy_residual,'max_sector_charge_commutator':charge_residual}


def gap_read(rng,edge,sector):
    m,levels=references(edge,sector)
    m=np.pad(m,((3*sector,3*(1-sector)),(0,0)))
    density=law.channel(law.seam_kraus(edge,math.sqrt(2)),
                        projector((m[:,0]+m[:,2])/math.sqrt(2)))
    banks={name:histogram(rng,[law.probability(density,e) for e in analyzers(m[:,0],m[:,2],name)],RAMSEY)
           for name in ('X','Y')}
    phase=angle_read(banks,COMPARISONS)
    interval=[-phase[1],-phase[0]]
    if not 0<interval[0]<levels[2]<interval[1]<math.pi:
        raise ArithmeticError('the low-to-high gap is unresolved or aliased')
    return {'banks':banks,'positive_gap_interval_99':interval}


def run():
    panels={f'{b}_{arm}':table(b,arm) for b in (0,1) for arm in ARMS}
    summaries={}
    for b in (0,1):
        gap=[references(edge,b)[1][2] for edge in EDGES]
        both=panels[f'{b}_both'];ordinary=panels[f'{b}_ordinary']
        double=float(both[:,:,0,2,0,2].sum())
        emitted=[]
        receiver_means={}
        for arm in ARMS:
            p=panels[f'{b}_{arm}'].sum((0,1))
            levels=[references(edge,b)[1] for edge in EDGES]
            mean=sum(float((p*np.array([*levels[k],0.]).reshape([4 if i==2*k+1 else 1 for i in range(4)])).sum())
                     for k in (0,1))
            receiver_means[arm]=mean
        additive=receiver_means['both']-receiver_means['first_only']-receiver_means['second_only']+receiver_means['cold']
        if (abs(double-.25)>1e-12 or ordinary[:,:,:,1:,:,:].sum()>1e-12
                or ordinary[:,:,:,:,:,1:].sum()>1e-12 or abs(additive)>1e-12):
            raise ArithmeticError('the paired transfer or missing-input control failed')
        if np.max(abs(both-panels[f'{b}_turn_disabled']))>1e-12:
            raise ArithmeticError('the turn-disabled transport control changed')
        summaries[str(b)]={'low_to_high_gaps':gap,'double_transfer_probability':double,
            'outgoing_energy_on_double_transfer':sum(gap),'initial_source_pair_clock_energy':sum(gap),
            'receiver_energy_means':receiver_means,'pair_specific_mean_energy_excess':additive,
            'ordinary_double_transfer_probability':float(ordinary[:,:,0,2,0,2].sum()),
            'receiver_material':'The same conjugate high rays supplied at the two source ports.'}
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        calibrations={f'{b}_{i}':gap_read(rng,edge,b) for b in (0,1) for i,edge in enumerate(EDGES)}
        banks={}
        for key,p in panels.items():
            bank=histogram(rng,p,SHOTS)
            count=int(np.asarray(bank['draws'])[:,:,0,2,0,2].sum())
            radius=signed_error(SHOTS,COMPARISONS)/2
            banks[key]={'bank':bank,'double_transfer_count':count,'original_starts':SHOTS,
                'double_transfer_probability_interval_99':[max(0.,count/SHOTS-radius),min(1.,count/SHOTS+radius)]}
        labs.append({'seed':seed,'independent_clock_calibrations':calibrations,'complete_sign_and_four_level_banks':banks})
    return {'schema':'oph.mv.paired_native_emission.v1','law_sha256':sha256(Path(law.__file__).read_bytes()).hexdigest(),
        'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),'edges':EDGES,'source_ports':[0,2],
        'receiver_ports':[1,3],'self_comparison_signs':'AA and BB plus on both initially pure contacts.',
        'summary':summaries,'operator_audit':audit(),'labs':labs,
        'premise_closed':'Same-trial loss of both commissioned source excitations and positive receiver clock-energy delivery on the exact antipodal-contact construct.',
        'mechanism':'Two independent retained comparison transfers, preserved by disabling the repair turn.',
        'radiation_interface':'No source-to-coexact-field/current map or actual Ampere history is established by these mode readers.',
        'execution':'Finite exact-sector matrices; full six-level pair branch audit; complete seeded multinomial draws, not physical laboratory acquisition.'}


if __name__=='__main__':run_cli(__file__,run)
