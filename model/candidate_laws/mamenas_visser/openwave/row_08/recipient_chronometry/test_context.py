import numpy as np

from .__main__ import context,table,operator_audit,covariant_instrument


def test_actual_clock_contexts_differ_even_after_center_and_scale():
    audit=operator_audit()
    for row in audit.values():
        assert row['best_rescaled_generator_residual']>.26
        assert row['supplied_active_rotation_intertwiner_residual']<1e-12
        assert row['coordinate_change_defect_covariance_residual']<1e-12
    assert audit['0_1']['recipient_rung_excess']<-.95
    assert audit['1_0']['recipient_rung_excess']>1.81


def test_clock_order_is_distinguished_by_same_complete_level_meter():
    for index in (0,1):
        for sector in (0,1):
            a=table(index,sector,1,'source_first',False,'e','source')
            b=table(index,sector,1,'recipient_last',False,'e','source')
            assert abs(a.sum()-1)<1e-12 and abs(b.sum()-1)<1e-12
            assert a[1,0,0,0]<1e-12
            assert b[1,0,0,0]>.004
            # Both active-clock/accepted-source bins have the same original mass.
            assert abs(a[1,0,0].sum()-b[1,0,0].sum())<1e-12


def test_active_frame_control_repairs_channel_not_just_spectrum_labels():
    for index in (0,1):
        for sector in (0,1):
            us,ur,r,hs,hr,transfer=context(index,sector)
            assert np.max(abs(ur@r-r@us))<1e-12
            for m in (1,8):
                for prep in ('g','e','h','eh_X','eh_Y'):
                    first=table(index,sector,m,'source_first',True,prep,'recipient')
                    last=table(index,sector,m,'recipient_last',True,prep,'recipient')
                    assert np.max(abs(first[:-1,0,0]-last[:-1,0,0]))<1e-12


def test_changed_covariant_comparison_is_complete_and_same_spatial_rotation():
    for row in covariant_instrument().values():
        assert row['complete_native_postservice_instrument_residual']<1e-12
        assert row['plus_inhomogeneous_clock_energy_commutator']<1e-12
        assert row['proper_real_rotation_residual']<1e-12
        assert row['accepted_full_triplet_map_residual']<1e-12
