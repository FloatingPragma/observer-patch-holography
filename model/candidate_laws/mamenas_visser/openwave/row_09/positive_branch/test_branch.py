import json
from pathlib import Path

import numpy as np

from .__main__ import actual_source,references,branches,law


def test_axial_host_emits_actual_upper_ray_and_conserves_native_generator():
    (m,energies),_=references()[0]
    source,paths,_,_=actual_source(2,1)
    assert abs(source[:,1,2].sum()-.5)<1e-13
    assert abs(source[:,2,1].sum()-.5)<1e-13
    assert np.count_nonzero(abs(source)>1e-13)==4
    h=m@np.diag(energies)@m.conj().T
    total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
    for sign in branches():
        for operator in sign:
            np.testing.assert_allclose(total@operator,operator@total,rtol=0,atol=1e-13)
    np.testing.assert_allclose(paths,.25*np.ones((2,2)),rtol=0,atol=1e-13)


def test_actual_emitted_ray_source_phase_not_replaced_by_absolute_value():
    receipt=json.loads(Path(__file__).with_name('results.json').read_text())
    for lab in receipt['labs']:
        assert lab['axial_blank_trace_calibration']['mu_interval_99'][0]<0<lab['axial_blank_trace_calibration']['mu_interval_99'][1]
        for name,source in lab['sources'].items():
            assert sum(np.array(source['source_sign_level_bank']['draws']).ravel())==receipt['shots_per_source_bank']
        for name,panel in lab['panels'].items():
            for setting in ('idle','active'):
                for bank in panel[setting].values():assert sum(bank['draws'])==receipt['shots_per_guide_bank']
            lo,hi=panel['reading']['centered_frequency_interval_99']
            assert hi<0 if name.startswith('e_over_g') else lo>0
            assert panel['reading']['second_time_complex_residual']<panel['reading']['second_time_allowance_99']
            if name.startswith('f_over_e'):
                assert lo<references()[0][0][1][1]<hi
