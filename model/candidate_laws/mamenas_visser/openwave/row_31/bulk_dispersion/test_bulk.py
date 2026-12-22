import numpy as np
from .gate import branches
from .source_check import gate


def test_actual_four_qutrit_decoder():
    assert gate()<1e-12


def test_recorded_winding_on_vacuum_and_odd_wave():
    _,_,grant=branches()
    w=np.array([0,1,-1])/np.sqrt(2)
    assert abs(np.vdot(w,8*grant@w)-np.exp(1j*np.pi/5))<2e-13
    assert abs(8*grant[0,0]-1)<2e-13


def test_broad_positive_pole_bridges_disjoint_lower_centres():
    from .bulk import merge_bands
    p=np.array([-2.,-.5,.25])
    widths=np.array([.1,.1,2.2])
    assert merge_bands(p,widths)==[[-2.1,2.45,3]]


def test_canonical_high_shell_detector_counts():
    import json
    import math
    from model.executable_model import carrier
    from .bulk import fixed_high_launch,STEP
    from .headline import HERE

    board=carrier.federation(1)
    record=json.loads((HERE/'results.json').read_text())['boards']['80']
    code=record['high_free_launch']['signed_address_coefficients']
    assert fixed_high_launch(board)==code
    assert all(code[a]==code[b] for a,b in board.external)
    wave=np.asarray(code,dtype=float)/np.linalg.norm(code)
    assert np.linalg.norm(board.laplacian()@wave-(5-math.sqrt(5))*wave)<2e-9
    odd=np.asarray([(wave[a]-wave[b])**2/2 for a,b in board.seams])
    expected_wrong=np.mean(1-abs(1+STEP*odd)**2)/2
    for lab in record['labs'].values():
        for plus,minus,wrong,_ in lab['separated_free'][2]['one_clock'].values():
            grants=plus+minus+wrong
            assert abs(wrong/grants-expected_wrong)<8*math.sqrt(expected_wrong/grants)
