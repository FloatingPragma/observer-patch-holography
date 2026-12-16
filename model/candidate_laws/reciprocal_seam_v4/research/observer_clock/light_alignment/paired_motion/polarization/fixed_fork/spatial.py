"""Free occupied modes, the parked charge and a reserved spatial release."""

import numpy as np
from scipy.fft import dct
from scipy.linalg import expm

from .. import motion, transport
from ..paid_path import compiler, path
from . import balance, fork

TIME = 29
NODES = 1024
ROUND = 2e-8


def bills(tree, strength, singular):
    """Price a full or empty pair above the lowest singly occupied mode."""
    h = tree.modes(strength, singular)
    base = np.linalg.eigvalsh(h[1:3, 1:3])[0]
    return np.array([h[0, 0].real-base, h[3, 3].real-base])


def occupied(ports, links, strength, number):
    """Run actual occupied preparations and detectors around a fixed free release."""
    q = ports.operator().toarray()
    u, sigma, vh = np.linalg.svd(q)
    n = len(q)
    if n > 4:
        raise ValueError("Use one reflecting booking for the full occupied check")
    frame = np.zeros((2*n, 2*n), complex)
    frame[n:, 1::2] = u
    frame[:n, ::2] = vh.conj().T
    line = path.Line(2*n, number)
    read = compiler.execute(line, compiler.commands(frame))
    prepare = compiler.execute(line, compiler.commands(frame.conj().T))
    tree = fork.Fork(links, None)
    free = np.ones((1, 1))
    # Local order is vacancy, A only, B only, both. Subtract the same
    # empty-array background on all inventories.
    for s in sigma:
        block = tree.modes(strength, s)
        free = np.kron(free, expm(-1j*TIME*(block-block[0, 0]*np.eye(4))))
    # Binary indices are 00,01,10,11. Exchange the A and B bit weights.
    ix = line.flags[:, np.arange(2*n)^1] @ (2**np.arange(2*n-1, -1, -1))
    actual = read @ free[np.ix_(ix, ix)] @ prepare
    raw = tree.modes(strength, 0.)
    field = np.diag(raw).real[1:3]-raw[0, 0].real
    target = expm(-1j*TIME*transport.hamiltonian(ports.operator(), field).toarray())
    independent = np.array([[np.linalg.det(target[np.ix_(dest, src)]) for src in line.words]
                            for dest in line.words])
    return dict(words=len(ix), error=np.max(abs(actual-independent)),
                inverse=np.max(abs(prepare @ read-np.eye(len(ix)))))


def packet(q, v, limit, tree, strength):
    """Compute each addition energy at interpolation nodes from the four-seat instrument."""
    if limit > 1.18 or min(bills(tree, strength, 0.)) < .025:
        raise ValueError("Check interpolation domain")
    sigma = limit*np.cos(np.pi*(np.arange(NODES)+.5)/(2*NODES))
    phase = np.array([np.exp(-1j*TIME*bills(tree, strength, s)[1]) for s in sigma])
    a = dct(phase, type=2)/NODES
    adj = q.conj().T.tocsr()

    def apply(w):
        return 2/limit**2*(q @ (adj @ w))-w

    newer, older = np.zeros_like(v), np.zeros_like(v)
    for c in a[:0:-1]:
        newer, older = c*v+2*apply(newer)-older, newer
    y = a[0]*v/2+apply(newer)-older
    if abs(np.linalg.norm(y)-1) > ROUND:
        raise ValueError("The added charge did not return to the decoder")
    return y


def rates(ports, v, y):
    at, = np.flatnonzero(ports.reports == 1631)
    p = abs(y.reshape(2, 2, -1))**2
    z = np.vdot(v, y)
    return np.array([1-p[:, :, at].sum(), p[:, 0].sum(), (1+z.real)/2, (1-z.imag)/2])


def predict(ports, q, v, readings):
    """The inverse receives only measured cost intervals and the neutral calibration."""
    remove, add = [readings["singles"][key]["price"] for key in balance.ARMS]
    mean = (remove+add)/2
    gap, dm = balance.radii(mean)
    offset, du = balance.radii((add-remove[::-1])/2)
    if mean[0] < .025 or ports.limit > 1.18:
        raise ValueError("Unresolved stationary cost")
    _, y = motion.interpolate(q, v, ports.limit, [], gap, TIME, nodes=NODES)
    y *= np.exp(-1j*TIME*(gap+offset))
    return dict(rates=rates(ports, v, y), width=TIME*(dm+du)+2*ROUND+motion.pad(),
                gap=mean, offset=offset, radius=du)


def trial(ports, links, strength, readings, rng):
    v = ports.packet(1631, tag=1, face=1)
    q = ports.operator()
    forecast = predict(ports, q, v, readings)
    tree = fork.Fork(links, None)
    y = packet(q, v, ports.limit, tree, strength)
    p = rates(ports, v, y)
    hits = motion.draw(rng, p)
    mismatch = abs(hits/motion.COPIES-forecast["rates"])
    if max(mismatch) > forecast["width"] or max(abs(hits/motion.COPIES-p)) > motion.pad():
        raise ValueError("The held packet missed the detector prediction")
    # Keep the one-per-pair preparation even on the shorter, unstable control.
    short = fork.Fork(links-1, None)
    shift = bills(short, strength, 0.)[1]-bills(tree, strength, 0.)[1]
    changed = rates(ports, v, y*np.exp(-1j*TIME*shift))
    control = motion.draw(rng, changed)
    if max(abs(control/motion.COPIES-changed)) > motion.pad():
        raise ValueError("Inspect the control frequencies")
    if max(abs(control[2:]/motion.COPIES-forecast["rates"][2:])) <= forecast["width"]:
        raise ValueError("Parked charge failed to distinguish the shorter trunk")
    return dict(prediction=forecast, actual=p, hits=hits, error=mismatch,
                control=changed, control_hits=control)
