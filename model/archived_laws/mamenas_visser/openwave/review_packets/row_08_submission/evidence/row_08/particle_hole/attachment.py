"""All-input source-marker attachment to actual native clock effects."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_02.acquisition import histogram
from ...row_20.experiment import clock,observe,service

CAL=2**28
FAMILY=262144
EDGES=((0,1),(0,5),(1,7))


def bounds(count,n):
    radius=math.sqrt(math.log(2*FAMILY/.01)/(2*n))
    return [max(0.,count/n-radius),min(1.,count/n+radius)]


def compute():
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    minus=(np.eye(36)-swap)/2
    effects=[]
    for sector in (0,1):
        effect=np.zeros((6,6),complex)
        for axis in range(3):
            v=np.eye(6)[:,3*sector+axis]
            effect+=np.einsum('abij,b,j->ai',minus.reshape(6,6,6,6),v.conj(),v)/3
        effects.append(effect)
    expected=[np.eye(6)/2-law.SECTORS[b]/6 for b in (0,1)]
    decoded=np.eye(6)/2+3*(effects[0]-effects[1])
    residual=max(float(np.max(abs(effects[b]-expected[b]))) for b in (0,1))
    residual=max(residual,float(np.max(abs(decoded-law.SECTORS[1]))))
    if residual>2e-13:raise ArithmeticError('the all-input Coulomb source attachment failed')
    calibrations={}
    for index,edge in enumerate(EDGES):
        waiting,meters=clock(edge,0)
        p=[observe(meters,law.channel(service(edge,s),waiting))[0] for s in (0,1)]
        idle=float(p[0][1]);gain=float(p[1][1]-p[0][1])
        if gain<=.1:raise ArithmeticError('the native clock source gain vanished')
        clock_effects=[idle*np.eye(6)+gain*e for e in effects]
        recovered=np.eye(6)/2+3*(clock_effects[0]-clock_effects[1])/gain
        error=float(np.max(abs(recovered-law.SECTORS[1])))
        if error>2e-13:raise ArithmeticError('clock-only marker differs from the source meter')
        labs=[]
        for seed in (828091,828103):
            rng=np.random.default_rng(seed+index)
            banks=[histogram(rng,q,CAL) for q in p]
            intervals=[bounds(b['draws'][1],CAL) for b in banks]
            g=[intervals[1][0]-intervals[0][1],intervals[1][1]-intervals[0][0]]
            if not 0<g[0]<gain<g[1]:raise ArithmeticError('native gain calibration failed')
            labs.append({'seed':seed+index,'complete_idle_active_clock_banks':banks,'gain_interval_99':g,
                'predicted_unit_excess_clock_difference_interval_99':[g[0]/3,g[1]/3]})
        calibrations[str(edge)]={'clock_effect_decode_residual':error,'computed_gain':gain,'labs':labs}
    return {'scope':'All six-dimensional density inputs: calibrated isotropic native comparison/clock effects recover the exact sector marker; no assumption about microscopic phase or particle name.',
        'equations':{'minus_effect':'I/2-P_b/6','clock_dark_effect':'D_idle I + G (I/2-P_b/6)',
            'marker':'I/2+3(E_minus,0-E_minus,1)=P1',
            'clock_marker':'I/2+3(D0-D1)/G=P1','excess':'marker(actual excitation)-marker(enrolled host)'},
        'max_all_input_effect_residual':residual,'actual_edge_clock_calibrations':calibrations,
        'same_source_consequence':{'incoming_defects':[[1,-1],[-1,1]],'restored_sources':[0,0],
            'departing_same_sector_excitations':[0,0]},
        'physical_scope':'This is the native finite Coulomb-source dictionary, including its clock probe and linear Green consumer. A force in coulombs or a far-field continuum law is not inferred.'}
