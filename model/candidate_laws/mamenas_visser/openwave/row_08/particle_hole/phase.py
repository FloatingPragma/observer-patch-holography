"""Actual source-clock phase on the departing neutral excitation."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import signed_error
from ...row_02.acquisition import analyzers,projector
from .__main__ import references,branches,RECEIVERS

SHOTS=2**30
FAMILY=262144


def probability(axes,turn_enabled=True):
    modes,levels,h=references();g0=modes[0][:,0];g1=modes[1][:,0]
    psi=(modes[1][:,1]+modes[1][:,2])/math.sqrt(2)
    source=projector(np.kron(psi,g0));selection=np.kron(law.SECTORS[0],law.SECTORS[1])
    rows=[]
    # Complete independent reference and source enrollment classes. The single
    # commissioned coherent class continues, every other record is terminal.
    for ref,prep in np.ndindex(36,36):
        if (ref,prep)!=(3,18):rows.append({'fate':'commissioning_complement','reference_class':ref,'source_class':prep,'probability':1/1296})
    for first,ops in enumerate(branches((0,1),True,turn_enabled)):
        density=law.channel(ops,source)
        neutral=selection@density@selection
        failed=float(np.trace(density-neutral).real)/1296
        rows.append({'fate':'source_word_10','source_sign':first,'probability':failed})
        source1=law.marginals(neutral)[1]
        pair=np.kron(source1,projector(g1))
        source_effects=[projector(modes[1][:,i]) for i in range(3)]+[law.SECTORS[0]]
        receiver_effects=analyzers(modes[1][:,1],modes[1][:,2],axes)
        for receiving,ks in enumerate(branches(RECEIVERS[1],True,turn_enabled)):
            out=law.channel(ks,pair)
            for i,source_effect in enumerate(source_effects):
                for j,receiver_effect in enumerate(receiver_effects):
                    p=law.probability(out,np.kron(source_effect,receiver_effect))/1296
                    if p < -2e-13:raise ArithmeticError('negative phase outcome')
                    rows.append({'fate':'receiving','source_sign':first,'receiving_sign':receiving,
                        'source_level':i,'receiver_outcome':j,'probability':max(0.,p)})
    if abs(sum(r['probability'] for r in rows)-1)>2e-12:raise ArithmeticError('incomplete coherent source transcript')
    return rows


def read(banks,sign):
    contrasts=[];radii=[];accepted=[]
    for axis in ('X','Y'):
        rows=banks[axis]['rows'];draws=banks[axis]['draws']
        c=np.zeros(3,dtype=np.int64)
        for row,count in zip(rows,draws,strict=True):
            if row['fate']=='receiving' and row['source_sign']==sign and row['receiving_sign']==0 and row['source_level']==0:
                c[row['receiver_outcome']]+=count
        n=int(c.sum())
        if n==0:raise ArithmeticError('unresolved neutral phase arrival')
        contrasts.append(float((c[0]-c[1])/n));radii.append(signed_error(n,FAMILY));accepted.append(n)
    z=complex(*contrasts);radius=math.sqrt(sum(x*x for x in radii))
    if abs(z)<=radius:raise ArithmeticError('the receiver phase has no contrast')
    phase=math.atan2(z.imag,z.real);error=math.asin(radius/abs(z))
    return {'accepted_X_Y_counts':accepted,'X_Y_contrasts':contrasts,'phase_interval_99':[phase-error,phase+error]}


def compute():
    gap=references()[1][1][1]
    arms={}
    for arm,turn in (('native',True),('turn_disabled',False)):
        p={axis:probability(axis,turn) for axis in ('X','Y')}
        labs=[]
        for seed in (829061,829073):
            rng=np.random.default_rng(seed);banks={}
            for axis,rows in p.items():
                values=np.maximum(0.,np.array([r['probability'] for r in rows]).round(15));values/=values.sum()
                draws=rng.multinomial(SHOTS,values)
                banks[axis]={'rows':rows,'draws':draws.tolist(),'original_starts':SHOTS}
            reads=[read(banks,sign) for sign in (0,1)]
            for sign,row in enumerate(reads):
                expected=-gap if turn and sign==1 else 0.
                if not row['phase_interval_99'][0]<expected<row['phase_interval_99'][1]:
                    raise ArithmeticError('the source-clock phase missed the actual receiver')
            if turn and not reads[1]['phase_interval_99'][1]<reads[0]['phase_interval_99'][0]:
                raise ArithmeticError('native source-turn phase is unresolved at receiver')
            labs.append({'seed':seed,'complete_banks':banks,'receiver_phase_by_source_sign':reads})
        arms[arm]={'labs':labs}
    return {'scope':'The actual first source AB-minus turn supplies the phase; AB-plus supplies none. On the accepted receiver AB-plus/source-ground record, the sector1 excited-plane payload reaches receiver7.',
        'source_sector1_context_order':['(e+h)/sqrt2','(e-h)/sqrt2','g'],
        'enrollment':'All36 independent reference classes and36 source classes retained; reference_class3 is sector0ground/sector1ground, source_class18 is sector1(e+h)/sqrt2 at0 andsector0ground at1 in that complete measurement context.',
        'selected_original_start_probability_per_source_sign':1/20736,
        'expected_native_minus_source_phase':-float(gap),'incoming_excitation_energy_support':[float(gap),float(2*gap)],
        'phase_signal':'Source-dependent native phase carried by the actual neutral excitation; no separate oscillator or controller phase is inserted.',
        'arms':arms}
