"""Interrogate the lowest circulating line on six registered Level 202 positions."""
import json
from math import comb, exp, factorial, log, log1p, pi, sqrt

import numpy as np
from scipy.linalg import eigh

from . import label_clock as clock

# Independent copies of the same zero-twist launch at each programmed link phase.
DEGREE = 7
TWISTS = .005*np.arange(1, 5)
WEIGHTS = np.array([8/5, -4/5, 8/35, -1/35])
DURATION = 6000
SHOTS = 2**42
CASES = (("lower", 9, 1.), ("lower", 8, 1.), ("upper", 9, 1.), ("lower", 9, .5))
EPS = sqrt(2*log(4*len(CASES)*len(TWISTS)/.01)/SHOTS)+1e-10
GUARD = 1e-11


def circuit(stock, seat):
    """Minimum longitudinal energy and radiative increment at each clockwise crossing."""
    data, _, fields, boundary, *_ = clock.source()
    if data["links"][:6] != [[i, (i+1) % 6] for i in range(6)]:
        raise ValueError("The closing exchange must use the recorded seam")
    div = np.zeros((10, len(boundary)))
    for i, (a, b) in enumerate(data["links"]):
        div[a, i], div[b, i] = 1, -1
    if (stock, seat) not in {case[:2] for case in CASES}:
        raise ValueError("Unregistered support")
    if stock == "upper":
        bank = data["checks"]["neutral"]
        fields = np.tile(bank[0]["base"]["field"], (6, 1))
        q = 0
    else:
        fields = fields[[0, 3, 1, 4, 2, 5]].copy()
        q = -3
    if seat == 8:
        # Colour +1 moves from 8 to 9, neutral weak upper from 9 to 8.
        fields[:, data["links"].index([8, 9])] -= 1
    charges = np.ones((6, 10))
    charges[:, :6] = q*np.eye(6)
    charges[:, seat] = -3-q
    np.testing.assert_array_equal(fields@div.T, charges)
    axis, theta, omega = clock.axes(boundary)
    longitudinal = fields-(fields@axis)@axis.T
    kick = -q*np.eye(len(axis))[:6]
    np.testing.assert_allclose(longitudinal+kick-(kick@axis)@axis.T,
                               np.roll(longitudinal, -1, axis=0), atol=1e-13)
    potential = np.sum(longitudinal**2, axis=1)/(2*clock.KAPPA)
    return potential, theta/clock.H, (kick@axis)/np.sqrt(2*clock.KAPPA*omega)


def displacement(x, degree):
    """Untruncated Weyl translation between number vectors of degrees <= degree."""
    z = exp(-x*x/2)
    a = np.empty((degree+1, degree+1))
    for m in range(degree+1):
        for n in range(degree+1):
            a[m, n] = z*sum(comb(m, k)*comb(n, k)*factorial(k)*x**(m-k)*(-x)**(n-k)
                            for k in range(min(m, n)+1))/sqrt(factorial(m)*factorial(n))
    return a


def operator(case, degree):
    stock, seat, gain = case
    v, nu, z = circuit(stock, seat)
    levels = np.argwhere(np.add.outer(np.arange(degree+1), np.arange(degree+1)) <= degree)
    basis = levels.T
    size = len(levels)
    diagonal = (v[:, None]+levels@nu+gain).ravel()
    shifts = []
    for steps in (1, 2):
        t = np.zeros((6, size, 6, size))
        for i in range(6):
            # Compose BEFORE either projection, in particular on 5 -> 0.
            delta = sum(z[(i+k) % 6] for k in range(steps))
            t[(i+steps) % 6, :, i] = np.prod([
                displacement(x, degree)[np.ix_(n, n)] for x, n in zip(delta, basis, strict=True)
            ], axis=0)
        shifts.append(t.reshape(len(diagonal), -1))
    # One-dimensional vacuum per position. Q starts at one field quantum.
    lower = min(v)+min(nu)
    coupling = gain**2*max(-np.expm1(-np.sum(z*z, axis=1)))
    return diagonal, *shifts, lower, coupling, gain


def analysis(op, phase):
    diag, t, t2, floor, b2, gain = op
    u = np.exp(1j*phase)
    m = gain/2*(u*t+u.conjugate()*t.T)
    h = np.diag(diag)-m
    values, vectors = eigh(h, driver="evd")
    value, vector = values[0], vectors[:, 0]
    one = h[::len(h)//6, ::len(h)//6]
    excited = np.linalg.eigvalsh(one)[1]
    ceiling = (excited+floor-sqrt((floor-excited)**2+4*b2))/2-GUARD
    gap = ceiling-value
    if gap <= 0:
        raise ArithmeticError("Lowest line unresolved")
    # Norm squared of the exact full residual. Only hopping can leak.
    hop = gain**2/2*(1+(u*u*np.vdot(vector, t2@vector)).real)
    loss = hop-np.linalg.norm(m@vector)**2
    if loss < -GUARD:
        raise ArithmeticError("Negative lost probability")
    r2 = max(loss, 0.)+np.linalg.norm(h@vector-value*vector)**2+GUARD
    return dict(value=value, radius=r2/gap+GUARD, gap=gap, sine=sqrt(r2)/gap,
                vector=vector, values=values, vectors=vectors, matrix=h)


def evolve(a, start):
    v = a["vectors"]
    return v@(np.exp(-1j*DURATION*a["values"])*(v.conj().T@start))


def changes(start, row):
    """Bound departures from a single phase, including all unresolved exchanges."""
    value, v = row["value"], row["vector"]
    miss = np.linalg.norm(start-v*np.vdot(v, start))+row["sine"]
    return 2*miss**2, [value-row["radius"], value+GUARD]


def extrapolation(gain, gap):
    # Isolate one analytic line on a circle in the complex phase plane.
    radius = log1p(.45*gap/gain)
    if radius <= max(TWISTS):
        raise ArithmeticError("Insufficient line separation")
    x = TWISTS/radius
    return gap/radius**2*(abs(WEIGHTS)@(x**8/(1-x*x)))


def measurement(base, shifted, rng):
    start = base["vector"]
    z = np.vdot(evolve(base, start), evolve(shifted, start))
    counts = rng.binomial(SHOTS, (1+np.array([z.real, z.imag]))/2)
    e0, (a, b) = changes(start, base)
    et, (c, d) = changes(start, shifted)
    if max(abs(d-a), abs(c-b))*DURATION >= pi:
        raise ArithmeticError("Unresolved turn")
    # Include the product of the two vector changes about their respective phases.
    error = e0+et+2*sqrt(e0*et)+DURATION*(base["radius"]+shifted["radius"]+2*GUARD)
    return dict(counts=counts.tolist(), contamination=error,
                prediction=[c-b, d-a], projected_overlap=[z.real, z.imag])


def infer(records, tail):
    if len(records) != len(TWISTS):
        raise ValueError("Incomplete turn series")
    k, error = 0., tail
    for phase, weight, row in zip(TWISTS, WEIGHTS, records, strict=True):
        counts = np.asarray(row["counts"])
        if (counts.shape != (2,) or counts.dtype.kind not in "iu" or
                counts.min() < 0 or counts.max() > SHOTS):
            raise ValueError("Bad quadrature counts")
        point = complex(*(2.*counts/SHOTS-1))
        radius = sqrt(2)*EPS+row["contamination"]
        if abs(abs(point)-1) > radius or not 0 <= radius < 1:
            raise ValueError("Inconsistent line visibility")
        angle = np.arcsin(radius)
        if abs(np.angle(point))+angle >= pi:
            raise ValueError("Wrapped phase")
        factor = 2*weight/(phase**2*DURATION)
        k -= factor*np.angle(point)
        error += abs(factor)*angle
    if k <= error:
        raise ValueError("Unresolved curvature")
    return dict(inverse=[k-error, k+error], inertia=[1/(k+error), 1/(k-error)])

def run(case, degree=DEGREE):
    op = operator(case, degree)
    base = analysis(op, 0)
    rng = np.random.default_rng(clock.reg.SEED+5+CASES.index(case))
    records = [measurement(base, analysis(op, phase), rng) for phase in TWISTS]
    tail = extrapolation(case[2], base["gap"])
    vacuum = base["vector"].reshape(6, -1)[:, 0]
    weights = [abs(clock.TAGS@vacuum[i::2])**2 for i in (0, 1)]
    return dict(case=case, energy=base["value"], uncertainty=base["radius"],
                gap=base["gap"], sine=base["sine"], tag_weights=np.array(weights).tolist(),
                records=records, tail=tail,
                **infer(records, tail))


if __name__ == "__main__":
    print(json.dumps([run(case) for case in CASES], allow_nan=False))
