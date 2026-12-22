import numpy as np

from .__main__ import assay,projector,selected_density,law


def test_actual_selected_specimen_and_isotropic_charge_for_arbitrary_polarization():
    rng=np.random.default_rng(125091)
    for b in (0,1):
        emitted,weight=selected_density(b,'emitted')
        host,_=selected_density(b,'host')
        assert abs(weight-.5)<1e-13
        assert abs(np.trace(law.SECTORS[b]@emitted)-1)<1e-13
        for _ in range(5):
            v=rng.normal(size=3)+1j*rng.normal(size=3);v/=np.linalg.norm(v)
            v=np.pad(v,(3*b,3*(1-b)))
            density=projector(v)
            for t in (0,1):
                p=assay(density,t)
                assert abs(p[:,1,:].sum()-(1/3 if t==b else .5))<1e-13
                np.testing.assert_allclose(p.sum(0),assay(host,t).sum(0),rtol=0,atol=1e-13)
        # Retaining axis records can distinguish polarization without changing charge.
        assert np.max(abs(assay(emitted,b)-assay(host,b)))>.01
