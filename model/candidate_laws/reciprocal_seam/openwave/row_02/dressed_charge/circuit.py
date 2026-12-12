"""Stationary phase and current of the released negative stock on a closed face."""

from dataclasses import dataclass
from itertools import product
from math import asin, log, pi, sin, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, eigsh
from scipy.special import eval_genlaguerre, gammaln

from .phase_consistency import doubled_errors
from ....electric import CHARGE_THIRDS, swap_term
from . import clock, path_clock as path, release

HOME = path.HOME
BIASES = (0., .1, .2, .3)
GUARD = 2.e-13  # arithmetic allowance on a difference of squared norms


@dataclass
class Ring:
    potential: np.ndarray
    jumps: np.ndarray
    frequencies: np.ndarray
    gain: float = 1.

    def links(self):
        return [(i, (i+1) % 6, z) for i, z in enumerate(self.jumps)]


def circuit(gain=1.):
    """Close the six-receiver path. Check even the last hop on the sharp columns."""
    words, boundary, fields = path.source()
    axis, theta, omega = path.axes(boundary)
    longitudinal = fields - fields @ axis @ axis.T
    sites = words["sites"]
    positions = words["path"]
    labels = [word["stocks"] for word in words["balanced"]["words"]]
    if len(set(positions)) != 6 or CHARGE_THIRDS[5] != -3:
        raise ValueError("Requires six distinct addresses and a negative lower.")
    kicks = []
    for i, a in enumerate(positions):
        target = (i+1) % 6
        b = positions[target]
        word = labels[i].copy()
        x, y = sites.index(a), sites.index(b)
        if (word[x], word[y]) != (5, 0):
            raise ValueError("Unexpected mobile preparation.")
        swap = swap_term(word[x], word[y])
        word[x], word[y] = swap.left, swap.right
        if word != labels[target]:
            raise ValueError("Mobile label failed to arrive.")
        v = np.zeros(len(fields[i]))
        v[words["edges"].index(sorted((a, b)))] = swap.flux * (1 if a < b else -1)
        kicks.append(v)
        np.testing.assert_allclose(longitudinal[i]+v-axis@(axis.T@v),
                                   longitudinal[target], atol=2e-14)
    winding = sum(kicks)
    orient = np.sign(winding @ boundary[:, 1])
    np.testing.assert_array_equal(winding, orient*3*boundary[:, 1])
    z = np.array(kicks) @ axis / np.sqrt(2*path.KAPPA*omega)
    if np.linalg.norm(z.sum(axis=0)) < .8:
        raise ValueError("The closing edge must transport the circulation.")
    return Ring((longitudinal**2).sum(axis=1)/(2*path.KAPPA), z, theta/path.H, gain)


def one_mode(z, cutoff):
    """Number-basis elements of the full real Weyl displacement."""
    m, n = np.indices((cutoff+1, cutoff+1))
    k, t = np.minimum(m, n), abs(m-n)
    scale = np.exp((gammaln(k+1)-gammaln(k+t+1)-z**2)/2)
    return scale * np.where(m >= n, z, -z)**t * eval_genlaguerre(k, t, z**2)


def compress(ring, cutoff):
    """Return P(F+V+J)P, PUP and P U² P. Occupations have bounded total degree."""
    levels = np.array([a for a in product(range(cutoff+1), repeat=len(ring.frequencies))
                       if sum(a) <= cutoff])
    n = len(levels)

    def translate(z):
        a = np.ones((n, n))
        for indices, shift in zip(levels.T, z, strict=True):
            a *= one_mode(shift, cutoff)[np.ix_(indices, indices)]
        return a

    def shift(jumps, stride):
        sources = (np.arange(6)-stride) % 6
        blocks = np.array([translate(jumps[i]) for i in sources])
        return sparse.bsr_matrix((blocks, sources, np.arange(7)), shape=(6*n, 6*n))

    free = (levels @ ring.frequencies + ring.potential[:, None]+ring.gain).ravel()
    kicks = ring.jumps
    return free, shift(kicks, 1), shift(kicks+np.roll(kicks, -1, axis=0), 2)


def tail(v, w, u, twice):
    """Squared norm of Q(Uv+U†w), including all omitted field occupations."""
    compressed = u@v + u.T@w
    whole = np.vdot(v, v) + np.vdot(w, w) + 2*np.vdot(w, twice@v).real
    error = float((whole-np.vdot(compressed, compressed)).real)
    if error < -GUARD:
        raise ArithmeticError("Inconsistent two-hop translation.")
    return max(0., error) + GUARD


def hessian(h, contact, derivative, f, u, twice, gain, mu, gap, sine, shift):
    """Relaxation at zero bias. The ground derivative is i times a real vector."""
    def solve(v):
        return h@v-mu*v+f*(f@v)

    rhs = derivative@f
    y, flag = cg(LinearOperator(h.shape, matvec=solve), -rhs, rtol=2e-12)
    if flag:
        raise ArithmeticError("Trial response solve failed.")
    norm = np.linalg.norm
    impulse = float(f @ (contact@f))
    trial = float(impulse + 4*y@rhs + 2*y@(h@y-mu*y))
    leak = tail(y+f, y-f, u, twice) * (gain/2)**2
    residual = sqrt(norm(h@y-mu*y+rhs)**2 + leak) + shift*norm(y) + sqrt(2)*gain*sine
    error = 2*gain*sine + 4*norm(y)*sqrt(2)*gain*sine + 2*shift*norm(y)**2
    lower, upper = trial-error-2*residual**2/gap, trial+error
    if not 0 < lower <= upper:
        raise ArithmeticError("No positive equilibrium response established.")
    return dict(impulse=(impulse-2*gain*sine, impulse+2*gain*sine),
                equilibrium=(lower, upper), inverse=(1/upper, 1/lower))


def spectra(ring, biases=BIASES, cutoff=6):
    """Use a vacuum Schur floor and a residual for the entire field complement."""
    gain = ring.gain
    low, _ = release.enclose(ring.potential, ring.frequencies, ring.links(), gain, order=0)
    floor = low["first"][0]-1e-10
    free, u, twice = compress(ring, cutoff)
    seed = np.random.default_rng(42).normal(size=len(free))
    reports = []
    for q in biases:
        phase = np.exp(1j*q) if q else 1.
        contact = (phase*u + phase.conjugate()*u.T)*(gain/2)
        a = (phase*u - phase.conjugate()*u.T)*(-gain/2)
        h = sparse.diags(free)-contact
        _, vectors = eigsh(h, k=1, which="SA", v0=seed, tol=1e-12)
        f = vectors[:, 0]/np.linalg.norm(vectors[:, 0])
        mu = float(np.vdot(f, h@f).real)
        gap = floor-2*gain*abs(sin(q/2))-mu
        if gap <= 0:
            raise ValueError("Bias too large for the first-line separation proof.")
        leak = tail(phase*f, phase.conjugate()*f, u, twice)*(gain/2)**2
        residual = sqrt(np.linalg.norm(h@f-mu*f)**2 + leak)
        err, sine = residual**2/gap, residual/gap
        current = float(-np.vdot(f, a@f).imag)
        home = float(abs(f[HOME*(len(f)//6)]))
        result = dict(bias=q, energy=(mu-err-1e-11, mu+1e-11),
                      gap=gap, home=max(0., home-sqrt(2)*sine)**2, sine=sine,
                      current=(current-2*gain*sine, current+2*gain*sine))
        if not q:
            result.update(hessian(h, contact, a, f, u, twice, gain, mu, gap, sine, err))
        reports.append(result)
    return reports

def herald(ring, report, duration=1024, repetitions=4):
    """Uniform coherent duration filter on the c5 vacuum at the launch address."""
    lo, hi = report["energy"]
    center = (lo+hi)/2
    gap = report["gap"]
    if not (0 < gap*path.H < pi and center+2*pi/path.H-gap >= 18):
        raise ValueError("First alias not isolated.")
    a = duration*path.H*(hi-lo)/4
    signal = (sin(a)/a if a else 1)**(2*repetitions)
    good = report["home"]*signal
    side = min(1., 1/(duration*sin(path.H*gap/2)))**(2*repetitions)
    high = clock.alias_weight(ring.potential, ring.frequencies, ring.links(), ring.gain,
                              HOME, 18.)
    if good <= side+high:
        raise ValueError("Filter does not separate the target.")
    return dict(success_lower=good, contamination=(side+high)/(side+high+good),
                tuned=center-ring.potential[HOME])


def read_energy(counts, n, contamination, tests, risk=.01):
    """Reconstruct the parked difference from the two complementary Ramsey panels."""
    data = np.asarray(counts)
    if not data.size or data.shape != (len(data), 2) or not np.all((0 <= data) & (data <= n)):
        raise ValueError("Need a valid pair of counts at each delay.")
    # Simultaneous two-sided bound on the means of signs. The off-line
    # spectral component can shift the complex visibility by at most 2p.
    radius = 2*sqrt(log(2*tests/risk)/n) + 2*contamination
    if radius >= sin(pi/3):
        raise ValueError("Insufficient precision to unfold successive turns.")
    delta = asin(radius)
    errors = (-delta, delta)
    estimate = 0.
    for step, (x, y) in enumerate(2*data/n-1):
        visibility = x+1j*y
        if not 1-radius <= abs(visibility) <= 1+radius:
            raise ValueError("The observations reject a clean phase.")
        phase = np.angle(visibility)
        if step == 0:
            if abs(phase)+delta >= pi:
                raise ValueError("First comparison crosses the phase cut.")
        else:
            phase += 2*pi*round((2*estimate-phase)/(2*pi))
            errors = doubled_errors(errors, phase-2*estimate, delta, "Unresolved turn count.")
        estimate = phase
    return ((estimate-delta)/(path.H*2**step), (estimate+delta)/(path.H*2**step))


def gains(intervals):
    lo, hi = intervals[0]
    return [(a-hi, b-lo) for a, b in intervals[1:]]


def secants(kinetic, biases=BIASES[1:]):
    """Every quadratic mass shell requires equal q²/K versus K slopes."""
    if len(kinetic) != len(biases) or any(lo <= 0 or lo > hi for lo, hi in kinetic):
        raise ValueError("Need positive gains for the registered biases.")
    ordinate = [(q*q/hi, q*q/lo) for q, (lo, hi) in zip(biases, kinetic)]
    result = []
    for i in range(len(kinetic)-1):
        dy = (ordinate[i+1][0]-ordinate[i][1], ordinate[i+1][1]-ordinate[i][0])
        dx = (kinetic[i+1][0]-kinetic[i][1], kinetic[i+1][1]-kinetic[i][0])
        if dx[0] <= 0:
            raise ValueError("Unresolved gain order.")
        ratios = [a/b for a in dy for b in dx]
        result.append((min(ratios), max(ratios)))
    return result


def compare(ring, seed=6148, n=4096, powers=21):
    """Run a line-only counter control and also bound arbitrary admissible counts."""
    reports = spectra(ring)
    rng = np.random.default_rng(seed)
    tests = 2*powers*len(BIASES)*2  # both charged gains
    samples, worst, panels = [], [], []
    for row in reports:
        panel = herald(ring, row)
        panels.append(panel)
        phase = panel["tuned"] * (path.H * 2.**np.arange(powers))
        probabilities = (1+np.column_stack((np.cos(phase), np.sin(phase))))/2
        counts = rng.binomial(n, probabilities)
        lo, hi = read_energy(counts, n, panel["contamination"], tests)
        samples.append((lo, hi))
        lower, upper = row["energy"]
        parked = ring.potential[HOME]
        # Include every interval that covers the true line on the joint event.
        worst.append((lower-parked-(hi-lo), upper-parked+(hi-lo)))
    slopes = secants(gains(worst))
    if slopes[0][1] >= slopes[1][0]:
        raise ArithmeticError("The clock cannot separate the two shell slopes.")
    return reports, panels, gains(samples), slopes


if __name__ == "__main__":
    for j in (1., .5):
        levels, filters, readings, bounds = compare(circuit(j))
        print("Gain", j, "inverse curvature", levels[0]["inverse"])
        print("Parked minimum yield", min(f["success_lower"] for f in filters))
        print("Contamination ceiling", max(f["contamination"] for f in filters))
        print("Counter control", readings)
        print("Admissible slopes", bounds)
