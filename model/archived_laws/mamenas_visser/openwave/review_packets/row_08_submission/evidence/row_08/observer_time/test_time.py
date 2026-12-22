import numpy as np
from scipy.linalg import expm
from .__main__ import registered_generator,native_partial,structural_audit,references


def test_actual_native_partial_family_is_group_on_each_full_triplet():
    h=registered_generator()
    for m,_ in references()[0]:
        rho=m@np.array([[.3,.02j,.04],[-.02j,.4,.05j],[.04,-.05j,.3]])@m.conj().T
        first=sum(k@rho@k.conj().T for k in native_partial(.37))
        second=sum(k@first@k.conj().T for k in native_partial(.61))
        once=sum(k@rho@k.conj().T for k in native_partial(.98))
        np.testing.assert_allclose(second,once,atol=3e-15,rtol=0)
        u=expm(-.98j*h)
        np.testing.assert_allclose(once,u@rho@u.conj().T,atol=3e-15,rtol=0)


def test_fractional_reader_distinguishes_whole_tick_generator_alias():
    audit=structural_audit()
    assert float(audit['aliased_generator_whole_tick_residual'])<2e-12
    assert audit['aliased_generator_quarter_tick_probability_gap']>.1
    assert audit['squared_exposure_group_defect']>.1
    assert audit['fiducial_spans']==[9,9]
    assert not audit['public_six_level_channel_is_full_M6_automorphism']
