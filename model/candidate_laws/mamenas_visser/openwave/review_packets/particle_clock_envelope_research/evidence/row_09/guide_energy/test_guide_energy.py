import numpy as np

from .__main__ import system,disposition


def test_actual_guide_total_generator_and_internal_reader_differ():
    guide,gamma,internal,generator,u,audit=system(0)
    initial=np.zeros(u.shape[0],complex);initial[:2]=1/np.sqrt(2)
    later=u@initial
    before=np.vdot(initial,internal@initial).real
    after=np.vdot(later,internal@later).real
    assert abs(before-gamma)<1e-12
    assert abs(after-1.5*gamma)<1e-12
    assert abs(np.vdot(later,generator@later)-np.vdot(initial,generator@initial))<1e-12
    assert audit['position_phase_mutation_conservation_residual']>1


def test_wire_divider_and_source_denominators_are_complete():
    guide,*_=system(0)
    for stop in (0,1,2):
        outcomes=disposition(guide,stop,.25,.25)
        assert all(x>=0 for x in outcomes)
        assert abs(sum(outcomes)+.5-1)<1e-12
