"""Attach the actual f/e ejectum to native finite Coulomb charge and current."""
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ...clock_readout import run_cli
from ...row_02.acquisition import projector
from ...row_20.comparison_green.instrument import meter,lean_labels
from ..native_energy_transfer.__main__ import branches,references

HERE=Path(__file__).resolve().parent
SHOTS=2**38; CAL=2**34; FAMILY=16384; AGES=512
SEEDS=(939061,939073); PORT=1
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
CONFIGS=tuple(combinations(range(12),2))+tuple((v,) for v in range(12))


def bank(rng,probabilities,n=SHOTS):
    p=np.asarray(probabilities,float)
    if p.min() < -2e-13 or abs(p.sum()-1)>2e-12:raise ArithmeticError('invalid native observer law')
    # Fix the multinomial's inputs before drawing. Structural-zero roundoff
    # otherwise changes the seeded stream across BLAS/eigensolver builds.
    weights=np.rint(np.maximum(p,0).ravel()*10**14).astype(np.int64)
    weights[np.argmax(weights)]+=10**14-int(weights.sum())
    sampling=weights/10**14
    if np.max(abs(sampling-p.ravel()))>2e-12:raise ArithmeticError('sampling canonicalization exceeds allowance')
    return {'probability':p.tolist(),'draws':rng.multinomial(n,sampling).tolist()}


def interval(yes,n):
    r=math.sqrt(math.log(2*FAMILY/.01)/(2*n))+2e-12
    return [max(0.,yes/n-r),min(1.,yes/n+r)]


def subtract(a,b):return [a[0]-b[1],a[1]-b[0]]
def scale(a,c):return sorted([a[0]*c,a[1]*c])


@cache
def actual_source(arm):
    refs,_=references(); m=refs[0][0]; host=m[:,1]
    donor={'emitted':m[:,2],'host':host,'standard':refs[1][0][:,0]}[arm]
    receiver_effect=law.SECTORS[1] if arm=='standard' else projector(donor)
    effects=[projector(m[:,i]) for i in range(3)]+[law.SECTORS[1]]
    source=np.zeros((2,4,4)); accepted=[]; selected=np.zeros((6,6),complex)
    target=3 if arm=='standard' else (2 if arm=='emitted' else 1)
    event=np.kron(projector(host),receiver_effect)
    for sign,ops in enumerate(branches()):
        output=law.channel(ops,projector(np.kron(donor,host)))
        for i,a in enumerate(effects):
            for j,b in enumerate(effects):source[sign,i,j]=law.probability(output,np.kron(a,b))
        conditioned=event@output@event
        received=np.trace(conditioned.reshape(6,6,6,6),axis1=0,axis2=2)
        accepted.append(float(np.trace(received).real));selected+=received
    admission=sum(accepted)
    if abs(admission-(1. if arm=='host' else .5))>2e-12:raise ArithmeticError('same emitter admission changed')
    remaining=source.copy();remaining[:,1,target]=0
    density=selected/admission
    tag=law.probability(density,law.SECTORS[1])
    if abs(tag-(arm=='standard'))>2e-12:raise ArithmeticError('actual receiving material tag changed')
    return remaining,np.array(accepted),density,source


def enroll(probability,arm):
    remaining,accepted,_,_=actual_source(arm)
    return np.r_[remaining.ravel(),(accepted[:,None]*np.asarray(probability)[None,:]).ravel()]


def conditional(record,width):
    counts=np.asarray(record['draws'][32:]).reshape(2,width).sum(0)
    n=int(counts.sum())
    if n<=0:raise ArithmeticError('actual selected source unresolved')
    return counts,n


def contact_audit():
    """All tagword blocks, all internal vectors and spectators share the return law."""
    identity=np.eye(36); projectors=[(identity+s*SWAP)/2 for s in (1,-1)]
    tags=[np.kron(a,b) for a in law.SECTORS for b in law.SECTORS]
    maximum=0.;sign_summed=0.
    board=cell()
    # The scalar compression of each outcome effect to every sharp input tag
    # block is an operator identity, so entangled spectators are included.
    for edge in board.seams:
        for setting in (0.,.3,math.sqrt(2)):
            ops=law.pair_kraus(law.seam_kraus(edge,setting))
            for ab,prior in enumerate(tags):
                a,b=divmod(ab,2)
                total=np.zeros((36,36),complex)
                for out,effect in enumerate(tags):
                    downstream=sum(k.conj().T@effect@k for k in ops)
                    unconditioned=sum(p@downstream@p for p in projectors)
                    expected=(1. if out==ab else 0.) if a==b else (.5 if out in (ab,2*b+a) else 0.)
                    maximum=max(maximum,float(np.max(abs(prior@unconditioned@prior-expected*prior))))
                    total+=unconditioned
                    if a!=b:
                        for p in projectors:
                            expected_branch=.25 if out in (ab,2*b+a) else 0.
                            sign_summed=max(sign_summed,float(np.max(abs(prior@p@downstream@p@prior-expected_branch*prior))))
                maximum=max(maximum,float(np.max(abs(total-identity))))
    if max(maximum,sign_summed)>3e-12:raise ArithmeticError('native tag-current factorization failed')
    return {'all_tag_block_effect_residual':f'{maximum:.6e}',
            'unlike_sign_destination_effect_residual':f'{sign_summed:.6e}',
            'domain':'All internal states in each committed tagword, arbitrary entangled spectators, all30nativeedges and three settings. Block-sector invariance proves setting-independent composition.'}


def propagation(retained=True):
    board=cell();n=board.n;k=len(board.seams)
    transition=np.eye(n)-board.laplacian().toarray()/(2*k) if retained else np.eye(n)
    p=np.eye(n)[:,PORT];total=np.zeros(n)
    for _ in range(AGES):total+=p;p=transition@p
    return total/AGES,p


@cache
def configuration_propagation(arm,retained=True):
    """Keep the actual cooled donor0: two holes, or one for the standard."""
    board=cell();n=len(CONFIGS);k=len(board.seams);indices={c:i for i,c in enumerate(CONFIGS)}
    transition=np.eye(n)
    if retained:
        for col,config in enumerate(CONFIGS):
            occupied=set(config)
            for a,b in board.seams:
                if (a in occupied)!=(b in occupied):
                    target=tuple(sorted(occupied.symmetric_difference((a,b))))
                    transition[indices[target],col]+=1/(2*k)
                    transition[col,col]-=1/(2*k)
    start=(0,) if arm=='standard' else (0,1)
    p=np.eye(n)[:,indices[start]];total=np.zeros(n)
    for _ in range(AGES):total+=p;p=transition@p
    if abs(p.sum()-1)>2e-12 or p.min() < -1e-13:raise ArithmeticError('configuration word lost mass')
    return total/AGES,p


def run():
    board=cell(); mapping=lean_labels(board);k=len(board.seams)
    average,last=propagation()
    unmarked,marked=meter((0,1));gain=float(marked[0][1]-unmarked[0][1])
    if gain<.08:raise ArithmeticError('calibrated Coulomb clock disappeared')
    refs,_=references();f=refs[0][0][:,2]
    witness=[]
    for arm in ('emitted','host','standard'):
        rho=actual_source(arm)[2]
        witness.append(float(np.trace((np.eye(36)-SWAP)/2@np.kron(rho,projector(f))).real))
    if max(abs(witness[0]),abs(witness[1]-.5),abs(witness[2]-.5))>2e-12:raise ArithmeticError('polarization witness lost source identity')
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        calibration=[bank(rng,p[0],CAL) for p in (unmarked,marked)]
        ci=[interval(b['draws'][1],CAL) for b in calibration];g=subtract(ci[1],ci[0])
        if g[0]<=0:raise ArithmeticError('clock gain interval unresolved')
        sources={};rows={}
        for arm in ('emitted','host','standard'):
            source_bank=bank(rng,actual_source(arm)[3].ravel(),2**26)
            witness_bank=bank(rng,enroll([1-witness[['emitted','host','standard'].index(arm)],witness[['emitted','host','standard'].index(arm)]],arm))
            wc,wn=conditional(witness_bank,2);wi=interval(int(wc[1]),wn)
            target=3 if arm=='standard' else (2 if arm=='emitted' else 1)
            accepted_source=int(np.asarray(source_bank['draws']).reshape(2,4,4)[:,1,target].sum())
            admission_interval=interval(accepted_source,2**26)
            expected_admission=1. if arm=='host' else .5
            if not admission_interval[0]<=expected_admission<=admission_interval[1]:
                raise ArithmeticError('actual source enrollment missed')
            if (arm=='emitted' and wi[1]>.1) or (arm!='emitted' and wi[0]<.4):
                raise ArithmeticError('actual source polarization witness unresolved')
            sources[arm]={'complete_sign_level_bank':source_bank,
                'actual_selected_probability':float(actual_source(arm)[1].sum()),
                'source_admission_interval_99':admission_interval,
                'polarization_witness_bank':witness_bank,'witness_accepted':wn,'witness_negative_interval_99':wi}
            reads={};currents={};control={}
            configurations,terminal_configurations=configuration_propagation(arm)
            stalled,_=configuration_propagation(arm,False)
            for v in range(12):
                def probabilities(words):
                    return np.array([mass*(unmarked[0] if v in config else marked[0]) for config,mass in zip(CONFIGS,words,strict=True)]).ravel()
                b=bank(rng,enroll(probabilities(configurations),arm));counts,n=conditional(b,3*len(CONFIGS))
                dark=int(counts.reshape(len(CONFIGS),3)[:,1].sum())
                reads[str(v)]={'bank':b,'accepted':n,'clock_dark_interval_99':interval(dark,n)}
                control[str(v)]=bank(rng,enroll(probabilities(stalled),arm))
            for a,b in board.seams:
                forward=sum(mass/2 for config,mass in zip(CONFIGS,configurations,strict=True) if b in config and a not in config)
                backward=sum(mass/2 for config,mass in zip(CONFIGS,configurations,strict=True) if a in config and b not in config)
                q=[forward,backward,1-forward-backward]
                record=bank(rng,enroll(q,arm));counts,n=conditional(record,3)
                currents[f'{a}/{b}']={'bank':record,'accepted':n,
                    'signed_current_interval_99':subtract(interval(int(counts[0]),n),interval(int(counts[1]),n))}
            rows[arm]={'terminal_readings':reads,'crossing_readings':currents,'ordinary_delivered_control':control,
                'mean_configuration_probability':configurations.tolist(),'terminal_configuration_probability':terminal_configurations.tolist()}
        comparisons={};fluxes={};control_comparisons={}
        for arm in ('emitted','standard'):
            voltage={};flux={};control_voltage={}
            for a,b in board.seams:
                def clock_difference(panel,ordinary=False):
                    intervals=[]
                    for v in (a,b):
                        if ordinary:
                            counts,n=conditional(panel['ordinary_delivered_control'][str(v)],3*len(CONFIGS))
                            intervals.append(interval(int(counts.reshape(len(CONFIGS),3)[:,1].sum()),n))
                        else:intervals.append(panel['terminal_readings'][str(v)]['clock_dark_interval_99'])
                    return subtract(intervals[0],intervals[1])
                d=subtract(clock_difference(rows[arm]),clock_difference(rows['host']))
                endpoints=[AGES*x/(2*k*y) for x in d for y in g]
                interval_v=[min(endpoints),max(endpoints)]
                forecast=0. if arm=='emitted' else AGES*(average[a]-average[b])/(2*k)
                if not interval_v[0]<=forecast<=interval_v[1]:raise ArithmeticError('same source native Green forecast missed')
                voltage[f'{a}/{b}']={'interval_99':interval_v,'computed_finite_forecast':forecast}
                i=subtract(rows[arm]['crossing_readings'][f'{a}/{b}']['signed_current_interval_99'],rows['host']['crossing_readings'][f'{a}/{b}']['signed_current_interval_99'])
                fi=scale(i,AGES/k)
                if not fi[0]<=forecast<=fi[1]:raise ArithmeticError('same source directed current missed')
                flux[f'{a}/{b}']={'interval_99':fi,'computed_finite_forecast':forecast}
                d=subtract(clock_difference(rows[arm],True),clock_difference(rows['host'],True))
                endpoints=[AGES*x/(2*k*y) for x in d for y in g]
                control_voltage[f'{a}/{b}']=[min(endpoints),max(endpoints)]
            comparisons[arm]=voltage;fluxes[arm]=flux;control_comparisons[arm]=control_voltage
        # A held edge away from the source distinguishes native transport from
        # merely retaining the same source tag on ordinary delivered registers.
        held=max((e for e in board.seams if PORT not in e),key=lambda e:abs(average[e[0]]-average[e[1]]))
        key=f'{held[0]}/{held[1]}'
        observed=comparisons['standard'][key]['interval_99'];ordinary=control_comparisons['standard'][key]
        if not (observed[0]>ordinary[1] or ordinary[0]>observed[1]):raise ArithmeticError('retained/delivered current distinction unresolved')
        labs.append({'seed':seed,'clock_calibration':calibration,'clock_gain_interval_99':g,
            'sources':sources,'panels':rows,'source_minus_host_voltage':comparisons,
            'source_minus_host_current':fluxes,'ordinary_source_minus_host_voltage':control_comparisons,'held_control_edge':list(held)})
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',Path(law.__file__),HERE.parent/'native_energy_transfer/__main__.py',
        HERE.parents[1]/'row_20/comparison_green/instrument.py',HERE.parents[1]/'row_20/charge_transfer/ChargeTransfer.lean',
        HERE.parents[1]/'row_20/experiment.py',HERE.parents[1]/'clock_readout.py',HERE.parents[1]/'row_02/acquisition.py',
        HERE.parent/'__main__.py',HERE.parents[5]/'model/executable_model/carrier.py',
        HERE.parents[5]/'Lean/Screen/SeamCurrentCarrierQuotient.lean',HERE.parents[5]/'Lean/Screen/DiscreteCoulombGreen.lean']
    return {'schema':'oph.mv.same_source_current_attachment.v1','shots_per_bank':SHOTS,'calibration_shots':CAL,
        'source_port':PORT,'marker_ages':AGES,'native_to_OPH_vertex_map':mapping,
        'native_contact_operator_audit':contact_audit(),'native_clock_gain':gain,
        'unit_excess_mean_hole_probabilities':average.tolist(),'unit_excess_terminal_hole_probabilities':last.tolist(),
        'hole_configurations':[list(c) for c in CONFIGS],
        'actual_field_source_words':'emitted f/e and host e/e retain cooled donor e at0 and receiver at1: two holes(0,1). Opposite/e standard retains donor e at0: one hole(0). No donor reset.',
        'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
        'sampling_probability_allowance':2e-12,'labs':labs,
        'closed_literal_clause':'The actual emitted f and axial e host generate identical calibrated finite Coulomb source/current records, while an actual opposite-sector standard changes the same instrument by one unit. This closes charge0 at the same native finite-Coulomb scope used for OW08.',
        'scope':'Literal finite charge0 ejectum; no universal Standard Model current, free-force, alpha, continuum far-field, or light-mass inference. Internal field sign tapes are analytically marginalized, not freshly archived.'}


if __name__=='__main__':run_cli(__file__,run)
