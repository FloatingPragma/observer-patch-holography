import numpy as np

from .__main__ import instrument,operator_audit,references


def test_same_event_source_cooling_receiving_heat_and_cold_control():
    for b in (0,1):
        for p in (0.,.25,1.):
            retained=instrument(b,p,True)
            ordinary=instrument(b,p,False)
            assert abs(retained[:,0,1].sum()-p/2)<1e-13
            assert abs(retained[:,1,0].sum()-p/2)<1e-13
            assert abs(retained[:,0,0].sum()-(1-p))<1e-13
            assert np.max(abs(ordinary[:,:,1:]))<1e-13
            assert np.max(abs(instrument(b,p,True,False)-retained))<1e-13
            assert np.max(abs(instrument(b,p,True,dephase_source=True)-retained))<1e-13


def test_complete_energy_and_charge_identity_on_full_pair():
    result=operator_audit()
    assert max(v for k,v in result.items() if k!='charge_mutation_residual')<2e-12
    for modes,energy in references()[0]:
        assert abs(energy[0])<1e-13
        assert 0<energy[1]<energy[2]
