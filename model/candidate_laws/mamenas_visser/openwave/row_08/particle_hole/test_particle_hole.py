import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .__main__ import SOURCE,RECEIVERS,branches,references,source_rows,receiving_response


def test_unconditioned_source_and_both_charge_orientations():
    rows=source_rows()
    assert abs(sum(r['probability'] for r in rows)-1)<1e-12
    for initial in np.ndindex(2,3,2,3):
        selected=[r for r in rows if r['input']==list(initial)]
        assert abs(sum(r['probability'] for r in selected)-1/36)<1e-12
        assert max(abs(r['clock_discrepancy']) for r in selected)<1e-12
    for ref in ((0,1),(1,0)):
        charged=[1-ref[0],2,1-ref[1],2]
        restored=sum(36*r['probability'] for r in rows if r['input']==charged and (r['output'][0],r['output'][2])==ref)
        assert abs(restored-.5)<1e-12


def test_plus_transfer_preserves_arbitrary_actual_excited_payload():
    modes,levels,h=references()
    for index,edge in enumerate(RECEIVERS):
        for sector in (0,1):
            m=modes[sector];g=m[:,0]
            for angle in (0.,.4,1.7):
                psi=(m[:,1]+np.exp(1j*angle)*m[:,2])/math.sqrt(2)
                initial=np.kron(psi,g)
                density=sum(np.outer(k@initial,(k@initial).conj()) for k in branches(edge)[0])
                select=np.kron(np.outer(g,g.conj()),np.eye(6))
                selected=select@density@select
                recipient=law.marginals(selected)[1]
                assert np.max(abs(recipient-np.outer(psi,psi.conj())/4))<1e-12
            assert abs(receiving_response(index,2,sector=sector)[0,0,2]-.25)<1e-12
            assert abs(receiving_response(index,2,False,sector=sector)[0,0,2])<1e-12


def test_work_degenerate_completion_preserves_all_present_native_operations():
    # An actual alternative to a physical-energy interpretation, not corrupt data.
    work=2*law.SECTORS[0]+5*law.SECTORS[1]
    total=np.kron(work,np.eye(6))+np.kron(np.eye(6),work)
    for edge in (SOURCE,*RECEIVERS):
        for ks in branches(edge):
            for k in ks:assert np.max(abs(total@k-k@total))<1e-12
    modes,levels,h=references()
    for m in modes:
        g=m[:,0];top=m[:,2]
        assert abs(np.vdot(top,work@top)-np.vdot(g,work@g))<1e-12
        assert np.vdot(top,h@top).real-np.vdot(g,h@g).real>.5
