"""Rotate all named ports and compare their free charge records."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, kron, eye

from .. import angular, motion, transport
from ..electric_turn import calibration, echo, pulse
from ..fixed_fork import fork, balance
from ..paid_path import crossing


def act(image, unit):
    perm = csr_matrix((np.ones(len(image)), (image, np.arange(len(image)))))
    return kron(eye(2), kron(unit, kron(eye(2), perm)), format="csr")


def error(h, turn):
    return float(np.max(abs(h @ turn-turn @ h)))


def witness(ports, h, centre, turn):
    """Difference port of one free count and a reorientation in the two orders."""
    p = np.column_stack([ports.packet(centre, k) for k in (0, 1)])
    launch = np.vstack((0*p, p))
    y = pulse.apply(h, turn @ launch)-turn @ pulse.apply(h, launch)
    return np.linalg.norm(y)**2/8


def transfers(ports, h, rng):
    pulse.error(ports)  # Check that the first calibration cannot wrap.
    responses = [pulse.matrix(ports, h, pulse.PITCH*axis) for axis in np.eye(3)]
    return calibrate(responses, rng)


def calibrate(axial, rng):
    """Construct the two perpendicular turns from three oriented responses."""
    gates, records, budget = [], [], []
    responses = list(axial)
    targets = list(transport.AXES)
    # Rotate between Y and its diagonal with Z. Repeat with just the Z
    # path reversed to test a sign invisible to every individual strength.
    for sign in (1, -1):
        responses.append((responses[1]+sign*responses[2])/2)
        targets.append((targets[1]+sign*targets[2])/np.sqrt(2))
    for m, target in zip(responses, targets, strict=True):
        work = calibration.observe(m, rng)
        s = calibration.strength(m)
        if not work["low"] <= s <= work["high"]:
            raise ValueError("Check calibration interval")
        gain = echo.match(work["value"])
        limits = echo.bound(work, gain)
        # Keep the actual accepted phase. Bound the omitted ports on every
        # inventory by the rank-six interchange estimate.
        a = echo.corrected(gain*s)
        miss = limits["amplitude"]
        budget.append(12*np.sqrt(2)*(miss+miss**2))
        projection = np.trace(target.conj().T @ m)/2
        residual = np.linalg.norm(m-projection*target)
        if residual > 1e-12 or abs(projection) < 1e-6:
            raise ValueError("The chosen pulse is not an axial transfer")
        gates.append(a/abs(a)*m/s)
        records.append(dict(calibration=work, strength=s, bound=limits,
                            miss=budget[-1], projection_error=residual))
    # Two oriented transfers implement each half turn up to common phase.
    x, y, z, diagonal, reversed_z = gates
    quarters = (diagonal.conj().T @ y, reversed_z.conj().T @ y)
    return (y.conj().T @ z, z.conj().T @ x), quarters, records, max(budget)


def returned(tree, strength, gamma, rng, allowance):
    """Start with A,B full after a turn. Move the extra B back to the empty store."""
    start = fork.WORDS.index((0, 1))
    h = sum(tree.terms(strength, 0.).values())+gamma*(np.eye(len(fork.WORDS))-tree.add)
    u = expm(-1j*balance.STOP*h)
    v = u[:, start]
    destination = fork.FLAGS[:, 3]
    rates = [abs(v[fork.START])**2]
    for phase in (1., 1j, -1j):
        state = u @ ((1-destination+phase*destination)*v)
        rates.append(abs(state[fork.START])**2)
    counts = motion.draw(rng, np.array(rates))
    if max(abs(counts/motion.COPIES-rates)) > motion.pad():
        raise ValueError("Check the returned charge frequencies")
    blank = balance.blank(gamma, rng)
    lo, hi = balance.signed_price(blank["gamma"], *counts)
    # Widen the detector intervals for pulse errors before dividing.
    p, q, plus, minus = [balance.interval(x)+allowance*np.array([-1, 1]) for x in counts]
    if min(p[0], q[0]) <= 0 or plus[1] >= minus[0]:
        raise ValueError("Unresolved withdrawal to the reference")
    differences = minus-plus[::-1]
    result = blank["gamma"]*differences/(2*p[::-1]*np.sqrt(q[::-1]))
    if result[0] > -hi or result[1] < -lo:
        raise ValueError("Check detector allowance")
    return dict(blank=blank, rates=rates, counts=counts, price=result)


def overlap(axes, n):
    """Interfere the two orders on the filled band and a constant charge or hole."""
    x, y = axes
    c = (x @ y).conj().T @ (y @ x)
    filled = np.linalg.det(c)**(2*n)
    rates = (1-np.real([filled*np.conj(c[0, 0]), filled, filled*c[0, 0]]))/2
    if min(rates) < -1e-10 or max(rates) > 1+1e-10:
        raise ValueError("Order comparison lost normalization")
    # In either order the added charge must finish in the input tag.
    if max(abs((x @ y)[1, 0]), abs((y @ x)[1, 0])) > 1e-12:
        raise ValueError("The chosen reference no longer addresses this charge")
    return np.clip(rates, 0., 1.)


def exchange(axes, rng):
    """Keep the same resting additions. Route both calibrated tag pairs together."""
    splitters = {}
    for k in (1, 2):
        line = crossing.Line(4, k)
        splitters[k] = [crossing.splitter(line, longer=flag) for flag in (False, True)]
    np.testing.assert_allclose(*splitters[1], rtol=0, atol=1e-12)
    trials = []
    for axis in axes:
        plus, minus = angular.filters(axis)
        hits = []
        for gate in splitters[2]:
            for other in (plus, minus):
                p = crossing.outputs(plus, other, gate)
                counts = rng.multinomial(motion.COPIES, p)
                if max(abs(counts/motion.COPIES-p)) > motion.pad():
                    raise ValueError("Check exchange rates including refusals")
                hits.append(counts)
        trials.append(hits)
    result = np.array(trials)
    rates = result[:, :, 0]/motion.COPIES
    if max(rates[:, 0]) > 1e-5 or max(abs(rates[:, 1]-.125)) > 1e-5:
        raise ValueError("The resting additions lost the common-output prediction")
    if rates[0, 2] < .12 or rates[0, 3] > .01:
        raise ValueError("Check the altered mixer against the selected X tags")
    return result


def compare(ports, images, centre, rng):
    q = ports.operator()
    scalar = ports.operator(coherent=False)
    links, strength = fork.capacity(ports.limit)
    tree = fork.Fork(links, None)
    a = np.diag(tree.modes(strength, 0.)).real
    costs = a[1:3]-a[0]
    h = transport.hamiltonian(q, costs)
    control = transport.hamiltonian(scalar, costs)
    if np.hypot(ports.limit, costs[1]) >= 1.2:
        raise ValueError("Unresolved one-count logarithm")
    axes, quarters, records, defect = transfers(ports, h, rng)
    n = len(ports.reports)
    # Four tag pairs per site, each using two interchanges per half turn.
    radius = 2*4*n*defect+1e-10
    if radius > 1e-7:
        raise ValueError("Too many occupied interchanges for the sign test")
    actual, fake = [], []
    for image, axis in zip((images[2], images[4]), axes, strict=True):
        u, s = act(image, axis), act(image, np.eye(2))
        if max(error(h, u), error(control, s)) > 1e-12:
            raise ValueError("Unresolved mixed directions")
        actual.append(u)
        fake.append(s)
    quarter, reversed_z = [act(images[1], m) for m in quarters]
    if error(h, quarter) > 1e-12 or error(h, reversed_z) < 1e-4:
        raise ValueError("The quarter turn changed the transport")
    if np.max(abs(actual[0] @ actual[1]+actual[1] @ actual[0])) > 1e-12:
        raise ValueError("The two orders did not differ by sign")
    if (fake[0] @ fake[1]-fake[1] @ fake[0]).nnz:
        raise ValueError("Incompatible spatial permutations")
    # These are difference-port probabilities, obtained by lifting the
    # checked two orders. The use of both arms costs four radius terms.
    p = [witness(ports, h, centre, u) for u in actual+fake]
    p += [witness(ports, control, centre, u) for u in fake]
    p += [witness(ports, h, centre, u) for u in (quarter, reversed_z)]
    hits = motion.draw(rng, np.array(p))
    if (min(hits[[2, 3, 7]])/motion.COPIES < .0001
            or max(abs(hits/motion.COPIES-p)) > motion.pad()):
        raise ValueError("Check permutation-only control")
    populations = np.array([4*n-1, 4*n, 4*n+1])
    rates = overlap(axes, n)
    parity = motion.draw(rng, rates)
    if max(abs(parity/motion.COPIES-[1., 0., 1.])) > motion.pad()+4*radius:
        raise ValueError("Unexpected order reading")
    receipt = returned(tree, strength, ports.weights.min(), rng, 2*radius)
    if not receipt["price"][0] <= costs[1] <= receipt["price"][1]:
        raise ValueError("Charge price changed under rotation")
    return dict(axes=records, radius=radius, probabilities=p, hits=hits,
                populations=populations, rates=rates, parity=parity, receipt=receipt,
                exchange=exchange(axes, rng))
