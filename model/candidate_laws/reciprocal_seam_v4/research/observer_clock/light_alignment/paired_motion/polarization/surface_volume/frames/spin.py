"""Operate the angular and exchange tests on the same reflected charge."""

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from ... import motion, transport
from ...electric_turn import pulse
from ...fixed_fork import fork
from ...rotated_chart import turn


def axial(bank, h, k):
    ports = bank.ports
    n = len(ports.reports)
    frames = len(bank.frames)
    one = np.ones(bank.size)/np.sqrt(bank.size)
    source = np.kron(np.eye(2), one[:, None])
    flag = np.repeat(bank.frames[:, k], n)
    detector = np.kron(np.eye(2), (one*flag)[:, None])
    plane = np.exp(1j*pulse.PITCH*ports.positions[:, k])
    phases = np.tile(plane, 4*frames)[:, None]
    launch = np.vstack((0*source, source))
    both = np.hstack((phases, phases, phases.conj(), phases.conj()))
    output = both.conj()*pulse.apply(h, both*np.tile(launch, (1, 2)))
    odd = (output[:, :2]-output[:, 2:])/2
    return np.vstack((detector, 0*detector)).conj().T @ odd


def act(image, unit):
    perm = csr_matrix((np.ones(len(image)), (image, np.arange(len(image)))))
    return kron(eye(2), kron(unit, perm), format="csr")


def witness(bank, h, op):
    site, = np.flatnonzero(bank.ports.reports == 5854)
    v = np.zeros((h.shape[0], 2), complex)
    for k in (0, 1):
        v[(2+k)*bank.size+site, k] = 1.
    diff = pulse.apply(h, op @ v)-op @ pulse.apply(h, v)
    return np.linalg.norm(diff)**2/8


def compare(bank, actions, images, homes):
    ports = bank.ports
    links, gain = fork.capacity(ports.limit)
    tree = fork.Fork(links, None)
    a = np.diag(tree.modes(gain, 0.)).real
    costs = a[1:3]-a[0]
    h = transport.hamiltonian(ports.operator(), costs)
    if np.hypot(ports.limit, costs[1]) >= 1.2:
        raise ValueError("Check the logarithm branch")
    pulse.error(ports)
    responses = [axial(bank, h, k) for k in range(3)]
    spatial = [bank.symmetry(actions[i], images[i]) for i in (2, 4, 1)]
    control = [act(s, np.eye(2)) for s in spatial]
    wrong = [witness(bank, h, op) for op in control]
    results = {}
    for home in homes:
        rng = np.random.default_rng([2026120202, home, 24])
        axes, quarters, records, defect = turn.calibrate(responses, rng)
        radius = 4*bank.size*defect+1e-10
        if radius > 1e-6:
            raise ValueError("Check total angular pulse allowance")
        correct = [act(s, m) for s, m in zip(spatial, (*axes, quarters[0]), strict=True)]
        if max(turn.error(h, g) for g in correct) > 1e-11:
            raise ValueError("The angular transport changed")
        if np.max(abs(correct[0] @ correct[1]+correct[1] @ correct[0])) > 1e-11:
            raise ValueError("Check the two orders")
        opposite = act(spatial[2], quarters[1])
        probabilities = np.r_[[witness(bank, h, g) for g in correct], wrong,
                              witness(bank, h, opposite)]
        hits = motion.draw(rng, probabilities)
        if min(hits[3:]/motion.COPIES) < .0001 or max(hits[:3]) > 0:
            raise ValueError("The rotation control lost contrast")
        order = turn.overlap(axes, bank.size//2)
        parity = motion.draw(rng, order)
        if max(abs(parity/motion.COPIES-[1., 0., 1.])) > motion.pad()+4*radius:
            raise ValueError("The filled array lost the order sign")
        price = turn.returned(tree, gain, ports.weights.min(), rng, 2*radius)
        results[home] = dict(pulses=records, radius=radius, probabilities=probabilities,
                             hits=hits, parity=parity, price=price,
                             exchange=turn.exchange(axes, rng))
    return results
