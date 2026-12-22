import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_30.native_record.routing import route,evolve
from ..emission_flight.__main__ import flight_coin
from ..native_energy_transfer.__main__ import references,EDGE


def test_actual_port_guide_is_one_common_scalar_times_a_unitary_on_all_code_inputs():
    rng=np.random.default_rng(42905)
    for level in (0,2):
        guide=route(level);n=len(guide['cells'])
        for setting in (0.,math.sqrt(2)):
            coin,phases,_=flight_coin(setting)
            for winding in (0,1,-1,2):
                q=2*math.pi*winding/n
                ramp=np.exp(1j*q*np.arange(n))/math.sqrt(n)
                U=np.diag(np.exp(1j*np.array([-q,q])))@coin
                # The same statement holds with an untouched entangled reference.
                reference=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
                reference/=np.linalg.norm(reference)
                columns=[]
                for ref in range(2):
                    incoming=ramp[:,None]*reference[:,ref][None,:]
                    actual=evolve(incoming,coin,guide)
                    expected=.25*ramp[:,None]*(U@reference[:,ref])[None,:]
                    np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-13)
                    columns.append(actual)
                assert abs(sum(np.linalg.norm(x)**2 for x in columns)-1/16)<1e-13
                centered=np.exp(1j*sum(phases)/2)*U
                np.testing.assert_allclose(np.linalg.det(centered),1,rtol=0,atol=1e-13)


def test_pair_reference_reads_relative_determinant_without_kraus_global_phase():
    (rays,_),_=references()[0];g,e,f=rays.T
    vacuum=np.kron(g,g);antisym=(np.kron(e,f)-np.kron(f,e))/math.sqrt(2)
    for setting in (0.,math.sqrt(2)):
        U=sum(law.seam_kraus(EDGE,setting))
        phase_g=np.vdot(g,U@g)
        restricted=np.column_stack((e,f)).conj().T@U@np.column_stack((e,f))/phase_g
        pair=np.vdot(antisym,np.kron(U,U)@antisym)/np.vdot(vacuum,np.kron(U,U)@vacuum)
        np.testing.assert_allclose(pair,np.linalg.det(restricted),rtol=0,atol=1e-13)
        for offset in (.321,-.719):
            V=np.exp(1j*offset)*U
            shifted=np.vdot(antisym,np.kron(V,V)@antisym)/np.vdot(vacuum,np.kron(V,V)@vacuum)
            np.testing.assert_allclose(shifted,pair,rtol=0,atol=1e-13)


def test_measured_records_keep_all_fates_and_trace_phase_correction_changes_the_forecast():
    record=json.loads(Path(__file__).with_name('results.json').read_text())
    successes=wrong_reference_failures=0
    for lab in record['labs']:
        for cal in lab['local_calibrations'].values():
            for collection in ('determinant_XY','split_XY'):
                for bank in cal[collection].values():assert sum(bank['draws'])==record['shots_per_local_calibration']
        for level in lab['levels'].values():
            for setting in ('idle','active'):
                for bank in level[setting]['banks'].values():assert sum(bank['draws'])==record['shots_per_guide_bank']
            for spatial in level['spatial'].values():
                for bank in spatial['banks'].values():assert sum(bank['draws'])==record['shots_per_guide_bank']
            for name,comparisons in level['comparisons'].items():
                for row in comparisons.values():
                    lo,hi=row['second_time_cosine_residual_interval_99']
                    assert lo<0<hi
                    a=row['returns']['1']['interval_99'];b=row['held_cosine_forecast_99']
                    assert a[0]<=b[1] and b[0]<=a[1]
                    successes+=1
                    wrong_reference_failures+=name=='active' and not row['uncentered_hits_centered_forecast']
        for control in lab['controls'].values():assert control['frequency_decoder'].startswith('inconclusive')
    assert successes==48 and wrong_reference_failures==22
