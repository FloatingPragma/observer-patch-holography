import numpy as np

from .__main__ import outputs,table,projector,references


def test_full_native_channel_transports_an_idle_reference_without_heralding():
    bell=np.array([1,0,0,1])/np.sqrt(2)
    rho=projector(bell)
    for sector,(m,_) in enumerate(references()[0]):
        result,aa_minus=outputs(rho,sector,'retained')
        assert abs(aa_minus-.25)<1e-13
        encode=np.kron(m[:,:2],np.eye(2))
        actual=encode.conj().T@sum(result)@encode
        expected=.5*rho+.25*np.kron(np.diag([1.,0.]),np.eye(2))
        np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-13)
        # The output has a negative partial-transpose eigenvalue, independent
        # of the three-setting witness used by the observer decoder.
        pt=actual.reshape(2,2,2,2).swapaxes(1,3).reshape(4,4)
        assert abs(np.linalg.eigvalsh(pt)[0]-(1-np.sqrt(5))/8)<1e-13
        for arm,target in (('retained',.625),('dephased',.375),('ordinary',.25)):
            c=[]
            for axis in ('X','Y','Z'):
                p=table(rho,sector,arm,axis,axis).sum((0,1))
                c.append(float((p*np.array([1,-1,0])[:,None]*np.array([1,-1])[None,:]).sum()))
            assert abs((1+c[0]-c[1]+c[2])/4-target)<1e-13
