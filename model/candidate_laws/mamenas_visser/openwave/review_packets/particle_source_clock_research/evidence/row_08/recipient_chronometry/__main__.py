"""Compare source and recipient native clock orders on the accepted transfer."""
from functools import cache
from hashlib import sha256
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import run_cli,signed_error
from ...row_02.acquisition import histogram
from ...row_09.__main__ import frame
from ..particle_hole.__main__ import references,SOURCE,RECEIVERS

HERE=Path(__file__).resolve().parent
OPPORTUNITIES=(0,1,8)
SHOTS=2**24
SEEDS=(838061,838073)
FAMILY=16384


@cache
def context(index,sector):
    modes,levels,h=references();src=modes[sector]
    edge=RECEIVERS[index]
    native=np.pad(frame(edge,sector),((3*sector,3*(1-sector)),(0,0)))
    w=sum(law.seam_kraus(edge,math.sqrt(2)))
    diagonal=native.conj().T@w@native
    if np.max(abs(diagonal-np.diag(np.diag(diagonal))))>1e-12:
        raise ArithmeticError('the native recipient calibration is not diagonal')
    f=-np.angle(np.diag(diagonal));order=np.argsort(f)
    native=native[:,order];energies=f[order]-min(f)
    if np.max(abs(energies-levels[sector]))>1e-12:raise ArithmeticError('the two native clock spectra differ')
    us=src.conj().T@sum(law.seam_kraus(SOURCE,math.sqrt(2)))@src
    ur=src.conj().T@w@src
    r=src.conj().T@native
    hs=np.diag(levels[sector]);hr=r@np.diag(energies)@r.conj().T
    swap=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    transfer=[(np.eye(9)+swap)/2,np.kron(ur,ur)@(np.eye(9)-swap)/2]
    return us,ur,r,hs,hr,transfer


def preparations():
    g,e,h=np.eye(3,dtype=complex)
    return {'g':g,'e':e,'h':h,'eh_X':(e+h)/math.sqrt(2),'eh_Y':(e+1j*h)/math.sqrt(2)}


def table(index,sector,opportunities,order,corrected,prep,meter):
    us,ur,r,hs,hr,transfer=context(index,sector)
    g=np.eye(3)[:,0];psi=preparations()[prep]
    detector=np.eye(3) if meter=='source' else r
    correction=r if corrected else np.eye(3)
    p=np.zeros((opportunities+2,2,4,4))
    weights=[math.comb(opportunities,k)/2**opportunities for k in range(opportunities+1)]
    if order=='source_first':
        for k,weight in enumerate(weights):
            incoming=np.kron(np.linalg.matrix_power(us,k)@psi,g)
            for sign,branch in enumerate(transfer):
                joint=(branch@incoming).reshape(3,3)
                for source in range(3):
                    vector=joint[source]
                    if sign==0 and source==0:vector=correction@vector
                    p[k,sign,source,:3]=weight*abs(detector.conj().T@vector)**2
    else:
        incoming=np.kron(psi,g)
        for sign,branch in enumerate(transfer):
            joint=(branch@incoming).reshape(3,3)
            for source in range(3):
                vector=joint[source]
                if sign==0 and source==0:
                    vector=correction@vector
                    for k,weight in enumerate(weights):
                        evolved=np.linalg.matrix_power(ur,k)@vector
                        p[k,sign,source,:3]=weight*abs(detector.conj().T@evolved)**2
                else:p[-1,sign,source,:3]=abs(detector.conj().T@vector)**2
    if p.min() < -1e-13 or abs(p.sum()-1)>2e-12:raise ArithmeticError('a calibration fate is missing')
    return p


def operator_audit():
    rows={}
    for index in (0,1):
        for sector in (0,1):
            us,ur,r,hs,hr,transfer=context(index,sector)
            a=np.diag([1.,.5,.5])
            defect=hr@a-a@hs
            # Allow an arbitrary real clock scale and center. A nonzero minimum
            # excludes repair by changing only units or energy zero.
            columns=np.column_stack([(a@hs).ravel(),a.ravel()])
            design=np.r_[columns.real,columns.imag]
            response=np.r_[(hr@a).ravel().real,(hr@a).ravel().imag]
            fit=np.linalg.lstsq(design,response,rcond=None)[0]
            residual=float(np.linalg.norm(hr@a-fit[0]*a@hs-fit[1]*a))
            corrected=float(np.max(abs(ur@r@a-r@a@us)))
            native=float(np.max(abs(ur@a-a@us)))
            u=np.exp(2j*np.pi*np.indices((3,3)).prod(0)/3)/math.sqrt(3)
            v=np.diag(np.exp(1j*np.array([.2,.7,1.1])))
            changed_hs=u@hs@u.conj().T;changed_hr=v@hr@v.conj().T
            changed_a=v@a@u.conj().T
            changed_defect=changed_hr@changed_a-changed_a@changed_hs
            gauge_error=float(np.max(abs(changed_defect-v@defect@u.conj().T)))
            if residual<1e-4 or native<1e-4 or corrected>2e-12:
                raise ArithmeticError('the native/context-corrected clock distinction disappeared')
            if gauge_error>2e-12:raise ArithmeticError('the coordinate covariance check failed')
            high=np.eye(3)[:,2];ground=np.eye(3)[:,0]
            native_excess=float(np.vdot(high,hr@high).real-np.vdot(ground,hr@ground).real)
            rows[f'{index}_{sector}']={'receiver_edge':RECEIVERS[index],
                'source_clock_high_minus_ground':float(hs[2,2].real),
                'actual_recipient_clock_high_minus_host':native_excess,
                'recipient_rung_excess':native_excess/float(hs[1,1].real),
                'native_one_step_intertwiner_residual':native,
                'generator_defect_frobenius':float(np.linalg.norm(defect)),
                'best_real_scale_and_center':fit.tolist(),
                'best_rescaled_generator_residual':residual,
                'coordinate_change_defect_covariance_residual':gauge_error,
                'supplied_active_rotation_intertwiner_residual':corrected,
                'actual_source_frame_after_recipient_clock':(abs(ur)**2).tolist()}
    return rows


def covariant_instrument():
    """A declared changed instrument, not the existing global-frame SWAP."""
    modes,levels,hs=references();swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    rows={}
    for index,edge in enumerate(RECEIVERS):
        rotation=np.zeros((6,6),complex);hr=np.zeros((6,6),complex);permutations=[]
        real_error=proper_error=geometry_error=0.
        for sector in (0,1):
            us,ur,r,hb,ht,transfer=context(index,sector);src=modes[sector]
            rotation+=src@r@src.conj().T;hr+=src@ht@src.conj().T
            block=(src@r@src.conj().T)[3*sector:3*sector+3,3*sector:3*sector+3]
            vectors=law.port_vectors()[sector];moved=vectors@block.T
            permutation=np.linalg.norm(moved[:,None,:]-vectors[None,:,:],axis=2).argmin(1)
            permutations.append(permutation.tolist())
            real_error=max(real_error,float(np.max(abs(block.imag))))
            proper_error=max(proper_error,float(abs(np.linalg.det(block)-1)))
            geometry_error=max(geometry_error,float(np.max(abs(moved-vectors[permutation]))))
        if permutations[0]!=permutations[1]:raise ArithmeticError('the two sectors use different spatial rotations')
        exchanged=np.kron(rotation.conj().T,rotation)@swap
        energy=np.kron(hs,np.eye(6))+np.kron(np.eye(6),hr)
        charge=np.kron(law.SECTORS[1],np.eye(6))+np.kron(np.eye(6),law.SECTORS[1])
        projectors=[(np.eye(36)+sign*exchanged)/2 for sign in (1,-1)]
        complete_ops=[k@projectors[sign] for sign in (0,1)
            for k in law.pair_kraus(law.seam_kraus(edge,0. if sign==0 else math.sqrt(2)))]
        complete=float(np.max(abs(sum(k.conj().T@k for k in complete_ops)-np.eye(36))))
        plus_energy=float(np.max(abs(energy@projectors[0]-projectors[0]@energy)))
        charge_error=float(np.max(abs(charge@exchanged-exchanged@charge)))
        ray_error=0.
        for sector in (0,1):
            src=modes[sector];g=src[:,0]
            incoming=np.column_stack([np.kron(src[:,i],rotation@g) for i in range(3)])
            select=np.kron(g.conj()[None,:],np.eye(6))
            actual=select@projectors[0]@incoming
            target=rotation@src@np.diag([1.,.5,.5])
            ray_error=max(ray_error,float(np.max(abs(actual-target))))
        if max(complete,plus_energy,charge_error,ray_error,real_error,proper_error,geometry_error)>2e-12:
            raise ArithmeticError('the declared covariant comparison failed its finite audit')
        rows[str(edge)]={'status':'Changed comparison and recipient-ground preparation; not the original native SWAP.',
            'exchange':'F_R=(R^dagger tensor R)F; recipient ground is Rg.',
            'common_A5_vertex_permutation':permutations[0],'proper_real_rotation_residual':max(real_error,proper_error,geometry_error),
            'complete_native_postservice_instrument_residual':complete,
            'plus_inhomogeneous_clock_energy_commutator':plus_energy,
            'sector_charge_commutator':charge_error,'accepted_full_triplet_map_residual':ray_error,
            'accepted_map':'R diag(1,1/2,1/2), and R/2 on the source excited plane.'}
    return rows


def conditional(bank,opportunities,k):
    counts=np.asarray(bank['draws'])[k,0,0]
    n=int(counts.sum())
    if n==0:raise ArithmeticError('the accepted clock context is unresolved')
    p=counts/n;radius=signed_error(n,FAMILY)/2
    return {'accepted':n,'probabilities':p.tolist(),
            'ground_probability_interval_99':[max(0.,float(p[0]-radius)),min(1.,float(p[0]+radius))]}


def rung(bank):
    counts=np.asarray(bank['draws'])[0,0,0];n=int(counts.sum())
    if counts[3]:raise ArithmeticError('a wrong-sector result has no declared clock rung')
    value=float(np.dot(counts,np.arange(4))/n)
    radius=signed_error(n,FAMILY)
    return [value-radius,value+radius]


def run():
    audit=operator_audit()
    panels={}
    for index in (0,1):
        for sector in (0,1):
            for corrected in (False,True):
                for order in ('source_first','recipient_last'):
                    for prep in preparations():
                        for meter in ('source','recipient'):
                            for m in OPPORTUNITIES:
                                key=f'{index}/{sector}/{int(corrected)}/{order}/{prep}/{meter}/{m}'
                                panels[key]=table(index,sector,m,order,corrected,prep,meter)
    for index in (0,1):
        for sector in (0,1):
            for m in OPPORTUNITIES:
                for prep in preparations():
                    for meter in ('source','recipient'):
                        a=panels[f'{index}/{sector}/1/source_first/{prep}/{meter}/{m}'][:-1,0,0]
                        b=panels[f'{index}/{sector}/1/recipient_last/{prep}/{meter}/{m}'][:-1,0,0]
                        if np.max(abs(a-b))>2e-12:raise ArithmeticError('active frame control did not restore covariance')
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed);banks={key:histogram(rng,p,SHOTS) for key,p in panels.items()}
        readings={}
        for index in (0,1):
            for sector in (0,1):
                first=conditional(banks[f'{index}/{sector}/0/source_first/e/source/1'],1,1)
                last=conditional(banks[f'{index}/{sector}/0/recipient_last/e/source/1'],1,1)
                if not first['ground_probability_interval_99'][1]<last['ground_probability_interval_99'][0]:
                    raise ArithmeticError('native clock order difference is unresolved')
                hi=rung(banks[f'{index}/{sector}/0/recipient_last/h/recipient/0'])
                lo=rung(banks[f'{index}/{sector}/0/recipient_last/g/recipient/0'])
                excess=[hi[0]-lo[1],hi[1]-lo[0]]
                exact=audit[f'{index}_{sector}']['recipient_rung_excess']
                if not excess[0]<exact<excess[1]:raise ArithmeticError('recipient rung difference missed its finite value')
                readings[f'{index}_{sector}']={'source_first':first,'recipient_last':last,
                    'actual_recipient_rung_excess_interval_99':excess}
        labs.append({'seed':seed,'complete_banks':banks,'readings':readings})
    source_total=float(sum(references()[1][b][2] for b in (0,1)))
    pairs={word:sum(audit[f'{i}_{b}']['actual_recipient_clock_high_minus_host'] for i,b in enumerate(word))
           for word in ((0,1),(1,0))}
    return {'schema':'oph.mv.recipient_chronometry.v1','law_sha256':sha256(Path(law.__file__).read_bytes()).hexdigest(),
        'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
        'summary':{'source_high_pair_clock_excitation':source_total,
            'actual_recipient_clock_pair_excess':{str(k):v for k,v in pairs.items()},
            'interpretation':'Uncorrected accepted transport does not intertwine these native source/recipient clock contexts; equal spectra do not close the time-generator attachment.',
            'scope':'A necessary-condition test of one source-to-recipient clock dictionary, not a mechanical-energy or radiation no-go.'},
        'operator_audit':audit,'opportunities':OPPORTUNITIES,'input_preparations':list(preparations()),
        'covariant_comparison_changed_instrument':covariant_instrument(),
        'count_axes':['active_clock_count_or_not_run','transport_sign','source_level','recipient_level'],
        'source_bindings':{'particle_hole_source':sha256((HERE.parent/'particle_hole/__main__.py').read_bytes()).hexdigest()},
        'input_sha256':{p.relative_to(HERE.parents[5]).as_posix():sha256(p.read_bytes()).hexdigest() for p in
            (HERE/'__main__.py',HERE/'PROTOCOL.md',HERE.parents[1]/'clock_readout.py',
             HERE.parents[1]/'row_09/__main__.py')},
        'labs':labs}


if __name__=='__main__':run_cli(__file__,run)
