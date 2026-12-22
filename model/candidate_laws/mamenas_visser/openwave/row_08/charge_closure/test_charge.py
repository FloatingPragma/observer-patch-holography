import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_09.__main__ import frame
from .__main__ import EDGE, inventory_audit, run


def test_actual_pair_has_equal_readings_for_every_sector_meter():
    for b in (0, 1):
        modes=np.pad(frame(EDGE,b),((3*b,3*(1-b)),(0,0)))
        for q0,q1 in ((0,1),(-1,1),(2,-7)):
            q=q0*law.SECTORS[0]+q1*law.SECTORS[1]
            means=[np.vdot(modes[:,i],q@modes[:,i]).real for i in (0,2)]
            np.testing.assert_allclose(means,[q0 if b==0 else q1]*2,atol=2e-14)


def test_spin_sign_is_not_the_full_menu_conserved_charge():
    data=run()
    assert data['summary']['largest_signed_meter_drift']['absolute_signed_charge_drift']>0.01
    assert len(data['signed_meter_all_settings'])==120


def test_retained_inventory_is_total_and_integrity_control_detects_loss():
    d=inventory_audit()
    assert d['branch_matrices_checked']==1440
    assert d['max_inventory_commutator']<1e-13
    assert d['sector_changing_control_residual']==1
