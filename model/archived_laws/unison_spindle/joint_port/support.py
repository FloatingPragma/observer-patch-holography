"""Support over the whole half line of fast clocks, including arbitrary phases."""
import numpy as np
from scipy.optimize import minimize

from .. import clock
from . import signals

FAST = 2*np.pi
ERROR = 1.e-6
LIMIT = np.log(1000)


def harmonics(eta, a, b, c):
    offset = (1-eta)/2 + eta*(abs(a)**2+abs(b)**2+abs(c)**2)
    s, t, u = (2*eta*v for v in (a.conj()*b, a.conj()*c, b.conj()*c))
    return np.stack((offset, s.real, s.imag, t.real, t.imag, u.real, u.imag))


def bound(z):
    """Absolute second derivative of either probability in inverse frequency."""
    gap = 2*np.sqrt(6)/5
    k = abs(z)
    speed = k/gap+k**2/(4*gap)
    accel = 3*(k/gap)**2+2*k**3/(2*gap**2)+k**4/(16*gap**2)
    return speed**2+accel


def face(table, grid, g, n):
    """For each mesh node maximize the last phase analytically."""
    coeff = table @ g
    x, y = coeff[:, 1::2], coeff[:, 2::2]
    s, t, u = (x+1j*y).T
    circle = np.exp(2j*np.pi*np.arange(n)/n)
    linear = t[:, None]+u[:, None]*circle.conj()
    values = coeff[:, :1]+(s[:, None]*circle).real+abs(linear)
    i, j = np.unravel_index(values.argmax(), values.shape)
    z = circle[j]
    w = np.exp(-1j*np.angle(linear[i, j]))
    return float(values[i, j]), grid[i], z, w


def mixture(table, grid, propose, p):
    """Choose comparison probabilities without opening any sign value."""
    guesses = [p*0+.5]
    weights = np.ones(1)
    q = guesses[0]
    for _ in range(24):
        g = (p-q)/(q*(1-q))
        ceiling, inv, z, w = face(table, grid, g, 1024)
        if ceiling-g@q < 1.e-4:
            break
        guesses.append(propose(inv, z, w))
        candidates = np.stack(guesses)
        def value(x):
            r = np.clip(x@candidates, 1.e-9, 1-1.e-9)
            loss = -(p@np.log(r)+(1-p)@np.log1p(-r))
            return loss, candidates @ ((r-p)/(r*(1-r)))
        result = minimize(value, np.r_[weights, 0.], method='SLSQP', jac=True,
                          constraints=dict(type='eq', fun=lambda x: x.sum()-1,
                                           jac=lambda x: np.ones_like(x)),
                          bounds=[(0., 1.)]*len(guesses), options={'ftol': 1.e-9})
        weights = result.x
        q = np.clip(weights@candidates, 1.e-6, 1-1.e-6)
    return q


def plan(d, p, *, ordered=False, nodes=32, phases=2048):
    """The expectation cap is valid for any q strictly between zero and one."""
    joint = signals.Joint(d)
    if ordered:
        fixed = signals.ordered(d)
        parts = lambda inv: fixed
        grid = np.zeros(1)
        curvature = 0.
    else:
        parts = joint.parts
        grid = np.linspace(0., 1/FAST, nodes+1)
        curvature = (grid[1]/2)**2*bound(joint.z)/2
    table = np.stack([harmonics(d['eta'], *parts(v)) for v in grid])
    def propose(inv, z, w):
        a, b, c = parts(inv)
        return signals.chance(d, a+b*z+c*w)
    q = mixture(table, grid, propose, p)
    g = (p-q)/(q*(1-q))
    value = face(table, grid, g, phases)[0]
    cost = value-g@q
    padding = abs(g)@(ERROR+d['eta']*(curvature+(np.pi/phases)**2/4))
    return p, q, float(cost), float(padding)


def score(plan, plus):
    p, q, cost, padding = plan
    log = np.where(plus, np.log(p/q), np.log((1-p)/(1-q))).sum()
    return dict(raw=float(log), cost=cost, padding=padding,
                log_test=float(log-cost-padding))


def reference(d):
    return signals.chance(d, signals.Joint(d).amplitude(clock.LOW)).clip(ERROR, 1-ERROR)
