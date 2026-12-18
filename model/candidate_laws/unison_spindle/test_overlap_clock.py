"""Independent spectral evolution of the hand under every clock hypothesis."""
import numpy as np
from scipy.integrate import quad

from ..chime import ports, sphere
from ..unison_loom import balance, connection, reader
from ..unison_weave.continuity import endpoints
from . import clock, law, overlap_clock as oc, spacing
from .clock import HERE
from .test_thermal import MANIFEST, compare, saved


def nonlinear_history(info,tape,signs):
    m = reader.layout(info)
    mesh = connection.Mesh(info)
    J = balance.observations(info,tape,signs)[2][:clock.STOP]
    T = len(J)
    slots = endpoints(info)[0]
    val,vec = np.linalg.eigh(ports.H[m.port])
    phase = (tape['lo'][:T]-tape['hi'][:T])/np.sqrt(12)
    terms = np.exp(1j*phase[:,:,None]*val)
    gates = (vec*terms[:,:,None,:])@connection.adj(vec)
    field = np.zeros_like(gates[0])
    links = [gates[0]]
    power = []
    for f in J:
        link,following = mesh.step(links[-1],field,f)
        change = connection.central(following-field)
        power.append(np.sum(change[slots]**2,axis=1))
        links.append(link)
        field = following
    return gates,links,np.array(power)


def independent(info,tape,signs,key):
    turns,links,power = nonlinear_history(info,tape,signs)
    m = reader.layout(info)
    codes = sphere._codes(info).reshape(m.n,-1,3).astype(int)
    # Independent quadrature over [-1,1].
    x,w = np.polynomial.legendre.leggauss(48)
    rates = dict(fixed=np.ones_like(power),stopped=np.zeros_like(power))
    for factor in (1,10):
        suffix = '' if factor==1 else '10'
        rates['integrated'+suffix] = sum(.5*wt*np.exp(-factor*power*t*t/(24*(1+t*t)))
                                          for t,wt in zip(x,w,strict=True))
        rates['endpoint'+suffix] = np.exp(-factor*power/48)
    for name in list(rates)[2:]:
        mean = rates[name].mean()
        rates['mean_'+name] = np.full_like(power,mean)
        rates['unit_'+name] = rates[name]/mean
    speed = np.stack(list(rates.values()))
    hand = np.tile(reader.RESET,(len(speed),m.n,1))
    val,V = np.linalg.eigh(law.G)
    stats = []
    for t in range(len(power)):
        modes = (hand@V.conj())*np.exp(-1j*clock.LOW*speed[:,t,:,None]*val)
        hand = modes@V.T
        # Apply home gates first, then transport moving hands.
        for stage in m.visits:
            i,j = m.pair[stage].T
            hand[:,i] = np.einsum('eij,nej->nei',turns[t,stage],hand[:,i])
            hand[:,j] = np.einsum('eji,nej->nei',turns[t,stage].conj(),hand[:,j])
            word = codes[i,t,m.slot[stage,0]]
            moving = stage[((word//27+word//9%3)%2==1)&(word//27!=word//3%3)]
            a,b = m.pair[moving].T
            hand[:,a],hand[:,b] = ((connection.adj(links[t][moving])@hand[:,b,:,None])[...,0],
                                   (links[t][moving]@hand[:,a,:,None])[...,0])
        end = np.flatnonzero(signs[t])
        plus = np.tile(reader.RESET,(len(end),1))
        plus[end%2==1,3] *= 1j
        stats.append(abs((hand[:,end]*plus.conj()).sum(axis=2))**2)
        hand[:,end] = reader.RESET
    q = np.concatenate(stats,axis=1)
    mask,proposed,result = oc.predicted(info,(tape['lo']-tape['hi'])[:clock.STOP])
    assert np.array_equal(mask,signs[:clock.STOP]!=0)
    assert set(rates)==set(result)
    for j,name in enumerate(rates):
        np.testing.assert_allclose(rates[name],proposed[name],rtol=0.,atol=2.e-7,err_msg=key)
        np.testing.assert_allclose(q[j],result[name],rtol=0.,atol=2.e-7,err_msg=key)


def test_all_probabilities():
    for key in MANIFEST:
        info,tape,signs,_ = spacing.receive(HERE/'records'/key)
        independent(info,tape,signs,key)


def test_rescoring_and_integration():
    r = oc.periods(np.array([[0.,.6,4.,12.]]))
    assert r['endpoint'][0,0]==r['integrated'][0,0]==1.
    for j,s in enumerate([.6,4.,12.],1):
        t = quad(lambda x:np.exp(-s*x*x/(24*(1+x*x))),0.,1.)[0]
        assert r['endpoint'][0,j]<t<1.
        assert abs(t-r['integrated'][0,j])<1.e-12
    compare(oc.report(),saved('overlap_clock'))
