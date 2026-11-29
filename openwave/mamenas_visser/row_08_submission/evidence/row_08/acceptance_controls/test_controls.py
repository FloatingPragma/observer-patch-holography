import numpy as np
from .__main__ import law,generator,source_rows,collection,references,partial


def test_null_control_still_moves_source_charge_and_material():
    for theta in (law.THETA,0.):
        rows,residual=source_rows(theta)
        modes,_,_=references()
        h=generator(theta)
        gaps=[(np.diag(m.conj().T@h@m).real-np.vdot(m[:,0],h@m[:,0]).real).tolist() for m in modes]
        fates,p,qualified=collection(rows,gaps)
        assert len(rows)==126 and len(fates)==4920
        assert abs(p[qualified].sum()-(1-2**-20)**12/324)<2e-12
        assert residual<2e-12
        if theta==0:assert all(f['receiver_excess'] in (0.,None) for f in fates)


def test_null_law_has_identity_full_triplet_flow_not_old_native_energy():
    assert np.max(abs(generator(0.)))==0
    for m in references()[0]:
        v=(m[:,0]+1j*m[:,1]+m[:,2])/np.sqrt(3)
        rho=np.outer(v,v.conj())
        for t in (.25,1.,2.):
            changed=law.channel(partial(0.,t),rho)
            np.testing.assert_allclose(changed,rho,atol=2e-15,rtol=0)
    assert np.linalg.norm(generator(law.THETA))>.1
