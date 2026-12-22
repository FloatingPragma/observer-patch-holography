"""Replay same-pair neutralization, full-register collection and all original fates."""
from hashlib import sha256
from functools import lru_cache
from pathlib import Path
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.reference import operators
from ...clock_readout import run_cli,angle_read
from ...row_02.acquisition import projector,analyzers
from ...row_30.native_record.routing import transposition
from ..particle_hole.__main__ import references,source_rows,branches
from ..observer_time.__main__ import registered_generator

HERE=Path(__file__).resolve().parent
ATTEMPTS=20
SHOTS=2**28
SEEDS=(858061,858073)
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)


def sampler_distribution(values):
    """Canonical detector probabilities before seeded sampling, as in histogram."""
    p=np.asarray(values,dtype=float)
    if not np.isfinite(p).all() or p.min() < -2e-12 or abs(p.sum()-1)>2e-12:
        raise ArithmeticError('incomplete sampler distribution')
    p=np.maximum(0,p.round(13))
    return p/p.sum()


@lru_cache
def compile_wire(level,source):
    """Earlier unknown-register compiler, first adjacent owner and same port."""
    board=federation(level)
    owner=min({b//12 if a//12==0 else a//12 for a,b in board.external if 0 in (a//12,b//12)})
    target=12*owner+source
    item=transposition(board,{source,target},source,target)
    labels=list(range(board.n));data={source,target};prefix=[]
    for a,b in item['primitive_swaps']:
        if b not in board.neighbours[a] or ((labels[a] in data)==(labels[b] in data)):
            raise ArithmeticError('compiler violated adjacency or opposite tag rule')
        prefix.append({'payload_position':labels.index(source),'cold_data_position':labels.index(target)})
        labels[a],labels[b]=labels[b],labels[a]
    if labels[target]!=source or labels[source]!=target:
        raise ArithmeticError('whole unknown register did not reach same-port target')
    if any((labels[a] in data)!=(a in data) for a in range(board.n)):
        raise ArithmeticError('completed tag pattern was not restored')
    m=len(prefix);w=1-2.**-ATTEMPTS
    p=[w**j*(1-w) for j in range(m)]+[w**m]
    if abs(sum(p)-1)>1e-13:raise ArithmeticError('retry complement missing')
    return {'level':level,'board_ports':board.n,'source':source,'target':target,
        'matched_clock_edge':[12*owner,12*owner+1],
        'native_path':item['native_path'],'primitive_swaps':item['primitive_swaps'],
        'timeout_prefix_locations':prefix,'complete_tag_restoration':True,
        'terminal_key':[f'timeout_after_{j}_exchanges' for j in range(m)]+['complete'],
        'terminal_probabilities':p,'complete_probability':p[-1],
        'final_payload_permutation_on_used_ports':{str(a):labels[a] for a in sorted({x for e in item['primitive_swaps'] for x in e})}}


def operator_audit():
    """Full36D retained comparison; separate tracial service witnesses."""
    modes,levels,h=references();total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
    errors=[]
    for b in (0,1):
        inj=np.eye(36)[:,[6*a+c for a in range(3*b,3*b+3) for c in range(3*(1-b),3*(1-b)+3)]]
        stay=np.kron(law.SECTORS[b],law.SECTORS[1-b]);move=np.kron(law.SECTORS[1-b],law.SECTORS[b])
        for sign in (1,-1):
            meter=(np.eye(36)+sign*SWAP)/2
            errors.extend([np.max(abs(stay@meter@inj-inj/2)),
                np.max(abs(move@meter@inj-sign*SWAP@inj/2)),np.max(abs(total@meter-meter@total))])
    witness=[];rho=np.eye(6)/6
    for level in range(3):
        for src in (0,1):
            g=compile_wire(level,src)
            for a,b in dict.fromkeys(tuple(e) for e in g['primitive_swaps']):
                for sign in (0,1):
                    output=law.channel(operators(a%12,b%12,sign),rho)
                    witness.append(np.max(abs(output-rho)))
    native=sum(law.seam_kraus((0,1),math.sqrt(2)));clock_errors=[]
    for level in range(3):
        for src in (0,1):
            edge=compile_wire(level,src)['matched_clock_edge']
            receiving=sum(law.seam_kraus(tuple(p%12 for p in edge),math.sqrt(2)))
            clock_errors.append(np.max(abs(receiving-native)))
    err=max(float(max(errors)),float(max(witness)),float(max(clock_errors)))
    if err>2e-12:raise ArithmeticError('native whole-register or clock attachment failed')
    return {'unknown_register_and_additive_source_generator_residual':float(max(errors)),
        'separate_tracial_witness_state_residual':float(max(witness)),
        'actual_matched_native_clock_operator_residual':float(max(clock_errors)),
        'global_signed_frame':'minus-exchange contributes minus1 to the entire unknown register, not a mode-relative phase',
        'witness_scope':'Tracial delivered states are invariant conditional on every sign and physical edge. Zero mean energy change; no pathwise work claim for witness outcomes.'}


def clock_attachment():
    """Join the actual native time generator to the exact enrolled source rays."""
    raw=registered_generator();modes,levels,positive=references();residual=[];centers=[]
    for b,m in enumerate(modes):
        block=m.conj().T@raw@m;center=float(block[0,0].real)
        centers.append(center)
        residual.append(np.max(abs(block-center*np.eye(3)-np.diag(levels[b]))))
    if max(residual)>2e-12:raise ArithmeticError('observer-time generator does not attach to this source')
    return {'same_source_generator_gap_residual':float(max(residual)),
        'sector_centers_unfixed_by_within_block_flow':centers,
        'scalar_cancellation':'source and reference contain one specimen in each sector; the two generator centers cancel from pair excess. Each export keeps its sector and uses that same-sector recipient ground.',
        'common_hand_units':'Divide all reported source/receiver gaps by the same positive hand phase per source appointment. Its measured interval is carried in observer_time/results.json.',
        'consumer':'Lean/Dynamics/StoneConverse.lean finiteStoneConverse_of_continuous and stoneFlow_generator_unique_up_to_real_scalar, on each actual invariant M3 source, with observer_time independent-hand and full-process premise receipt.'}


def source_fates():
    """All36 reference by36 source classes and every source sign/level outcome."""
    rows=source_rows();out=[];gaps=references()[1]
    for ref in np.ndindex(2,3,2,3):
        eligible=ref[1]==ref[3]==0 and ref[0]!=ref[2]
        for ri,row in enumerate(rows):
            b,l,c,j=row['output'];charge=row['input'][0]==1-ref[0] and row['input'][2]==1-ref[2]
            restored=eligible and (b,c)==(ref[0],ref[2]);hot=[i for i,x in enumerate((l,j)) if x>0]
            dispatch=restored and len(hot)==1;energy=float(gaps[b][l]+gaps[c][j])
            out.append({'reference':list(ref),'source_row':ri,'source_input':row['input'],
                'source_sign':row['source_sign'],'source_output':row['output'],
                'probability':row['probability']/36,'charged_pair_input':charge and eligible,
                'charge_restored':restored,'dispatch':dispatch,
                'hot_source':hot[0] if dispatch else None,
                'source_clock_excess':energy if restored else None,
                'terminal_reason':None if dispatch else ('reference_ineligible' if not eligible else
                   'source_charge_not_restored' if not restored else 'zero_or_two_excited_no_collection')})
    if abs(sum(r['probability'] for r in out)-1)>2e-12:raise ArithmeticError('source complement lost')
    return out


def full_fates(level,wire=True):
    source=source_fates();rows=[];qualified=[]
    for i,r in enumerate(source):
        if not r['dispatch'] or not wire:
            rows.append({'source_fate':i,'wire_terminal':None,'probability':r['probability'],
                'receiver_excess':0.,'source_excess':r['source_clock_excess']})
            qualified.append(False);continue
        g=compile_wire(level,r['hot_source'])
        for terminal,p in enumerate(g['terminal_probabilities']):
            complete=terminal==len(g['primitive_swaps'])
            payload_at=g['target'] if complete else g['timeout_prefix_locations'][terminal]['payload_position']
            recipient=float(r['source_clock_excess']) if payload_at==g['target'] else 0.
            source_energy=float(r['source_clock_excess']) if payload_at==r['hot_source'] else 0.
            rows.append({'source_fate':i,'wire_terminal':terminal,'probability':r['probability']*p,
                'payload_position':payload_at,'receiver_excess':recipient,'source_excess':source_energy,
                'spare_or_corridor_excess':float(r['source_clock_excess'])-recipient-source_energy,
                'complete':complete})
            qualified.append(r['charged_pair_input'] and complete)
    p=sampler_distribution([r['probability'] for r in rows])
    if abs(sum(r['probability'] for r in rows)-1)>2e-12:raise ArithmeticError('original fates incomplete')
    return rows,p,np.array(qualified)


def signed_wire_tape(rng,g):
    labels=list(range(g['board_ports']));attempts=[];frame=1
    for a,b in g['primitive_swaps']:
        tape=[]
        for _ in range(ATTEMPTS):
            o=int(rng.integers(4));tape.append(o)
            if o%2:
                labels[a],labels[b]=labels[b],labels[a];frame*=1 if o==1 else -1
                break
        attempts.append([a,b,tape])
        if tape[-1]%2==0:
            return {'completed':False,'attempts':attempts,'payload_position':labels.index(g['source'])}
    return {'completed':True,'attempts':attempts,'global_frame':frame,'payload_position':labels.index(g['source'])}


def coherent_rows(sector,axis,turn=True,wire=True,dephase=False):
    """Actual first source turn, neutralized word, unknown-register compiler."""
    m,levels,h=references();b=sector;other=1-b
    psi=(m[b][:,1]+m[b][:,2])/math.sqrt(2)
    rho=projector(np.kron(psi,m[other][:,0]));select=np.kron(law.SECTORS[other],law.SECTORS[b])
    source=branches((0,1),True,turn);g=compile_wire(0,1);w=g['complete_probability'] if wire else 0.
    effects=analyzers(m[b][:,1],m[b][:,2],axis);rows=[]
    rows.append({'fate':'commissioning_complement','probability':1295/1296})
    for sign,ks in enumerate(source):
        density=law.channel(ks,rho);neutral=select@density@select
        reduced=law.marginals(neutral)[1];q=float(np.trace(reduced).real)
        rows.append({'fate':'source_not_neutral','source_sign':sign,'probability':(.5-q)/1296})
        if dephase:
            reduced=sum(projector(m[b][:,l])@reduced@projector(m[b][:,l]) for l in (0,1,2))
        for j,effect in enumerate(effects):
            p=law.probability(reduced,effect)
            rows.append({'fate':'complete','source_sign':sign,'receiver_outcome':j,'probability':w*p/1296})
        rows.append({'fate':'wire_refused_or_bypassed','source_sign':sign,'probability':(1-w)*q/1296})
    if abs(sum(r['probability'] for r in rows)-1)>2e-12:raise ArithmeticError('coherent fates incomplete')
    return rows


def coherent_read(banks,sign):
    conditioned={}
    for axis,bank in banks.items():
        draws=np.zeros(3,dtype=np.int64)
        for row,count in zip(bank['rows'],bank['draws'],strict=True):
            if row['fate']=='complete' and row['source_sign']==sign:draws[row['receiver_outcome']]+=count
        conditioned[axis]={'draws':draws.tolist()}
    return {'accepted_counts':[sum(v['draws']) for v in conditioned.values()],
        'phase_interval_99':angle_read(conditioned,4096)}


def run():
    """Same-pair measured charge removal and source-clock energy export, all fates."""
    source=source_fates();geometry={f'{l}/{s}':compile_wire(l,s) for l in range(3) for s in (0,1)}
    exact={};probabilities={}
    for level in range(3):
        rows,p,q=full_fates(level);probabilities[level]=(rows,p,q)
        rate=float(p[q].sum());prediction=geometry[f'{level}/0']['complete_probability']/324
        if abs(rate-prediction)>2e-12:raise ArithmeticError('charged one-hot denominator incorrect')
        no_wire=full_fates(level,False)
        if any(r['receiver_excess'] for r in no_wire[0]):raise ArithmeticError('bypass has unexplained remote energy')
        exact[str(level)]={'complete_charged_one_hot_original_probability':rate,
            'finite_fate_count':len(rows),'no_wire_remote_excess':0.,
            'positive_source_gap_support':[[float(x) for x in lev[1:]] for lev in references()[1]],
            'source_classes':'all4 one-hot e/h classes, both heterogeneous reference orientations; zero/two excited and reference-ineligible classes terminal'}
        exact[str(level)]['charged_ground_pair_charge_removal_original_probability']=sum(r['probability'] for r in source if r['charged_pair_input'] and r['charge_restored'] and r['source_clock_excess']==0.)
        exact[str(level)]['neutral_one_hot_dispatch_original_probability']=sum(r['probability'] for r in source if r['dispatch'] and not r['charged_pair_input'])
    labs={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed);banks={}
        for level,(rows,p,q) in probabilities.items():
            draws=rng.multinomial(SHOTS,p);accepted=int(draws[q].sum())
            # Count-weighted totals use integer units of displayed precision;
            # floating eigenvalue last bits must not amplify into a replay drift.
            energy_in=sum(int(n)*int(round(source[r['source_fate']]['source_clock_excess']*10**12)) for r,n,ok in zip(rows,draws,q) if ok)
            energy_out=sum(int(n)*int(round(r['receiver_excess']*10**12)) for r,n,ok in zip(rows,draws,q) if ok)
            if energy_in!=energy_out:raise ArithmeticError('same-pair ledger not closed')
            banks[str(level)]={'original_starts':SHOTS,'draws':draws.tolist(),'qualified_count':accepted,
                'qualified_source_excess_sum':energy_in/10**12,'qualified_remote_excess_sum':energy_out/10**12,
                'display_precision_units_per_appointment_gap':10**12,
                'qualified_source_excess_integer_sum':energy_in,'qualified_remote_excess_integer_sum':energy_out,
                'qualified_residual_fraction':abs(energy_in-energy_out)/energy_in,
                'signed_retry_examples':[signed_wire_tape(rng,geometry[f'{level}/{s}']) for s in (0,1)]}
        coherence={}
        for b in (0,1):
            for label,turn,wire,dephase in [('native',True,True,False),('turn_disabled',False,True,False),
                                          ('path_read',True,True,True),('no_wire',True,False,False)]:
                banks2={}
                for axis in ('X','Y'):
                    rows=coherent_rows(b,axis,turn,wire,dephase);p=sampler_distribution([r['probability'] for r in rows])
                    banks2[axis]={'rows':rows,'draws':rng.multinomial(2**30,p).tolist(),'original_starts':2**30}
                entry={'complete_banks':banks2}
                if label in ('native','turn_disabled'):
                    entry['readings']=[coherent_read(banks2,s) for s in (0,1)]
                    for s,reading in enumerate(entry['readings']):
                        target=-float(references()[1][b][1]) if turn and s==1 else 0.
                        lo,hi=reading['phase_interval_99']
                        if not lo<target<hi:raise ArithmeticError('source-produced receiver phase missed')
                coherence[f'{b}/{label}']=entry
        labs[str(seed)]={'all_start_collection':banks,'same_source_phase':coherence}
    dependencies=[HERE/'__main__.py',HERE/'PROTOCOL.md',Path(law.__file__),
        HERE.parent/'particle_hole/__main__.py',HERE.parents[1]/'row_30/native_record/routing.py',
        HERE.parents[1]/'row_30/native_record/DESIGN.md',HERE.parent/'observer_time/__main__.py']
    return {'schema':'oph.mv.matched-clock-wire.v1','summary':exact,'operator_audit':operator_audit(),
        'same_source_time_attachment':clock_attachment(),
        'input_sha256':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in dependencies},
        'source_fates':source,'geometry':geometry,
        'terminal_fates':{str(l):v[0] for l,v in probabilities.items()},'labs':labs,
        'clock_consumer':'observer_time supplies the same fixed-source continuous M3 observer-time family. The matched native receiving seam equals(0,1) as an operator; whole-register wire intertwines every source observable and every member of that family.',
        'scope':'Apparatus-mediated same-pair charge recombination and neutral positive source-time-generator export. No spontaneous free photon, Maxwell species, intrinsic mass, SI clock or Lorentz proper-time claim.'}


if __name__=='__main__':run_cli(__file__,run)
