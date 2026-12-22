import numpy as np

from .__main__ import build_completion, completions, two_state_step, histories


def test_completions_preserve_complete_source_law_but_change_product_reader():
    z=np.exp(-1j*np.array([.7,.01,.05])/64)*np.array([.999,.99999,.999])
    energy=.04;g=.002
    old,loss=two_state_step(z,energy,g)
    p=histories(old,loss,stops=(1,2))
    counts=[]
    for particles in completions(energy).values():
        c=build_completion(z,particles,g);v=c['embedding']
        np.testing.assert_allclose(c['step']@v,v@old,atol=1e-15)
        completed=histories(c['step'],c['loss'],stops=(1,2))
        where=np.argmax(abs(v),axis=0)
        for n in p:np.testing.assert_allclose(completed[n][:,where],p[n],atol=1e-14)
        counts.append(c['product_count'][c['emitted_index']])
        wrong=build_completion(z,particles,0.)
        assert np.max(abs(wrong['step']@v-v@old))>1e-5
    assert counts==[1,2,2,2]
