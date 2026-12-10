"""Two finite charged paths, a herald at the emitter, and a remote Ramsey read."""
from pathlib import Path
from hashlib import sha256
import argparse
import json
import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from ....openwave.row_04.released_phase import WIRING, load_chart, prepare
from ....openwave.row_30.collective_response import geometry

HERE = Path(__file__).resolve().parent
SOURCE, METER = 1557806886, 1557806150
H, KAPPA = 1/3, 18


def circuit(chart, stocks, face, station, direction):
    """A winding and four cleanup exchanges restore the exact labelled stock word."""
    rim = list(chart.faces[face])
    i = rim.index(station)
    path = [rim[(i+j*direction)%len(rim)] for j in range(len(rim))]
    ops = list(zip(path,path[1:]+path[:1])) + [(path[j],path[j+1]) for j in range(4,0,-1)]
    state = stocks.copy()
    pulses = []
    for u,v in ops:
        edge = tuple(sorted((u,v)))
        moved = swap_term(state[u],state[v])
        read = int(moved.flux)*(1 if u<v else -1)
        curr = np.zeros(len(chart.edges))
        curr[chart.edges.index(edge)] = read
        pulses.append(curr)
        state[u],state[v] = moved.left,moved.right
    assert state==stocks
    return pulses,ops


class Chamber:
    def __init__(self, boundary):
        self.C = np.array(boundary,dtype=float)
        self.K = self.C.T @ self.C
        self.k,self.V = np.linalg.eigh(self.K)
        self.nu = np.sqrt(self.k-H**2*self.k**2/4)
        self.phase = np.exp(-2j*np.arcsin(H*np.sqrt(self.k)/2))

    def coords(self,a,b):
        a,b = self.V.T@a,self.V.T@b
        v = np.sqrt(self.nu)
        return (v*a+1j*(b-H*self.k*a/2)/v)/np.sqrt(2*KAPPA)

    def history(self, pulses):
        # The projection retains all transverse shifts. After the loop the two
        # arms have the same longitudinal field because their final charges agree.
        a = np.zeros(3)
        b = np.zeros(3)
        coherent = np.zeros(3,dtype=complex)
        for pulse in pulses:
            inc = np.linalg.solve(self.K,self.C.T@pulse)
            a += inc
            coherent = self.phase*(coherent+self.coords(inc,np.zeros(3)))
            b -= H*self.K@a
            a += H*b
        np.testing.assert_allclose(coherent,self.coords(a,b),atol=3e-14)
        return coherent


def setup():
    chart = load_chart()
    w = json.loads(WIRING.read_text())
    _,_,_,D,C=geometry(w)
    room=Chamber(C)
    shot=next(limb for limb in prepare(chart,False) if CHARGE_THIRDS[limb.stocks[METER]]==-3)
    assert CHARGE_THIRDS[shot.stocks[SOURCE]]==1 and not set(chart.faces[0]) & set(chart.faces[2])
    forward,pa=circuit(chart,shot.stocks,2,SOURCE,1)
    back,pb=circuit(chart,shot.stocks,2,SOURCE,-1)
    probe,pp=circuit(chart,shot.stocks,0,METER,1)
    for pulses,wanted in [(forward,-room.C[:,2]),(back,room.C[:,2]),(probe,3*room.C[:,0])]:
        np.testing.assert_array_equal(sum(pulses),wanted)
        assert not np.any(np.array(D,dtype=float)@sum(pulses))
    return room,w,(forward,back,probe),(pa,pb,pp)


def scores(d,b):
    s = np.vdot(d,d).real
    overlap=np.exp(-2*s)
    p=np.vdot(d,b)
    vacuum=np.exp(-np.vdot(b,b).real/2)
    mixture=vacuum*np.cos(2*p.imag)
    cross=vacuum*overlap*np.cosh(2*p.real)
    odd=(mixture-cross)/(1-overlap)
    even=(mixture+cross)/(1+overlap)
    return vacuum,mixture,odd,even,(1-overlap)/2


def spaced(moves,spacing):
    idle=np.zeros_like(moves[0])
    return [pulse for move in moves for pulse in [idle]*(spacing-1)+[move]]


def fock_check(d,beta,cut):
    """Independent oscillator-number calculation on the occupied cross-section."""
    from scipy.linalg import expm
    from scipy.special import factorial
    n=np.arange(cut)
    s=np.vdot(d,d).real
    b=np.vdot(d,beta)/np.sqrt(s)
    other=np.vdot(beta,beta).real-abs(b)**2
    creation=np.diag(np.sqrt(n[1:]),-1)
    unit=expm(b*creation-b.conjugate()*creation.T)
    coeff=np.sqrt(s)**n/np.sqrt(factorial(n))
    scores=[]
    for parity in (1,0):
        vec=coeff*(n%2==parity)
        vec=vec/np.linalg.norm(vec)
        scores.append(float((np.vdot(vec,unit@vec)*np.exp(-other/2)).real))
    return scores


def sampled(vac, mixture, odd, even, herald):
    from scipy.stats import beta
    rng=np.random.default_rng(7832911)
    raw={}
    def bank(key,mean,n,signed=True):
        p=(1+mean)/2 if signed else mean
        k=int(rng.binomial(n,p))
        tail=.01/14   # seven binary banks, joint coverage at least 99%
        lo=0. if k==0 else beta.ppf(tail,k,n+1-k)
        hi=1. if k==n else beta.ppf(1-tail,k+1,n-k)
        if signed:
            lo,hi=2*lo-1,2*hi-1
        raw[key]=dict(positive=k,admitted=n,interval=[float(lo),float(hi)])
        return lo,hi
    # The coherent background's phase is allowed to differ from the collision arms.
    # Rotate a dedicated blank reference to its peak, and count its other quadrature too.
    vx=bank('vacuum_X',vac,8_000_000)
    vy=bank('vacuum_Y',0,8_000_000)
    bound=np.hypot(max(map(abs,vx)),max(map(abs,vy)))
    interval=bank('source_odd',herald,24_000_000,signed=False)
    marked=bank('source_route_marked_X',mixture,48_000_000)
    number_bright=int(rng.binomial(48_000_000,1-herald))
    bright=bank('other_herald_X',even,number_bright)
    raw['other_herald_X']['launches']=48_000_000
    # Infer a held coincidence using only the other stations' binary counts.
    # Tracing/marking the source gives exactly the mixture of both heralds.
    forecasts=[(m-(1-p)*e)/p for m in marked for p in interval for e in bright]
    number_odd=int(rng.binomial(4_000_000,herald))
    dark=bank('held_odd_X',odd,number_odd)
    raw['held_odd_X']['launches']=4_000_000
    # Validate sign reversal without any adjustment to the released field or calibration.
    opposed=bank('held_odd_reversed_analyzer',-odd,number_odd)
    assert max(forecasts)<-bound and dark[1]<-bound and opposed[0]>bound
    assert min(forecasts)<dark[0]<dark[1]<max(forecasts)
    excess = -dark[1]-bound
    distance = excess/2
    return dict(seed=7832911,confidence=.99,raw=raw,
                distance_from_coherent_mixtures_lower=float(distance),
                weight_outside_any_pure_coherent_reference_lower=float(distance**2),
                nonclassical_weight_lower=float(excess/(1-bound)),
                positive_coherent_mixture_visibility_upper=float(bound),
                held_forecast_from_calibrations=[float(min(forecasts)),float(max(forecasts))])


def run():
    room,w,(f,b,p),ops=setup()
    src1,src2=[room.history(spaced(r,7)) for r in (f,b)]
    # The conditional means share a potentially nonzero center (birth field
    # and motion). A common phase reference removes it from the real fringe.
    waits=13
    listen=spaced(p,7)
    quiet=[np.zeros_like(p[0])]*4
    instrument=listen+quiet+listen+quiet+listen
    d=(src1-src2)/2 * room.phase**(waits+len(instrument))
    beta=room.history(instrument)
    vacuum,mix,odd,even,h=scores(d,beta)
    assert abs(h*odd+(1-h)*even-mix)<1e-12
    s=np.vdot(d,d).real
    assert abs(np.vdot(d,beta))>1e-3
    for cut in (32,48):
        np.testing.assert_allclose(fock_check(d,beta,cut),[odd,even],atol=1e-12,rtol=0)
    # Restoring source-arm labels removes their interference on the receiver.
    assert max(abs(mix),abs(vacuum))<=vacuum+1e-15
    numbers=sampled(vacuum,mix,odd,even,h)
    return dict(release='20261203-electric-seams-v1',manifest_sha256=w['manifestSHA256'],
                wiring_sha256=sha256(WIRING.read_bytes()).hexdigest(),
                source=SOURCE,receiver=METER,source_paths=ops[:2],receiver_path=ops[2],
                calendar=dict(source_comparisons=70,between_apparatuses=waits,
                              receiver_comparisons=len(instrument),comparisons_per_swap=7,
                              receiver_windings=3,between_receiver_windings=4),
                action_unit=KAPPA,centered_odd_mode_mean_coherent_occupation=float(s),
                conditioned_centered_one_quantum_probability=float(s/np.sinh(s)),
                model=dict(odd_herald=float(h),vacuum=float(vacuum),marked=float(mix),
                           odd=float(odd),other_herald=float(even),
                           zero_receiver_drive=float(scores(d,np.zeros(3))[2])),
                banks=numbers)


def verify(actual,saved):
    if isinstance(actual,dict):
        assert actual.keys()==saved.keys()
        for k in actual:
            verify(actual[k],saved[k])
    elif isinstance(actual,(list,tuple)):
        assert len(actual)==len(saved)
        for a,b in zip(actual,saved,strict=True):
            verify(a,b)
    elif isinstance(actual,float):
        assert abs(actual-saved)<2e-10
    else:
        assert actual==saved


if __name__=='__main__':
    pars=argparse.ArgumentParser(description=__doc__)
    pars.add_argument('--write',action='store_true')
    args=pars.parse_args()
    result=run()
    dst=HERE/'readings.json'
    if args.write:
        dst.write_text(json.dumps(result,indent=2)+'\n')
    else:
        verify(result,json.loads(dst.read_text()))
    print(result['model'],result['banks']['held_forecast_from_calibrations'],
          result['banks']['raw']['held_odd_X'],result['banks']['positive_coherent_mixture_visibility_upper'])
