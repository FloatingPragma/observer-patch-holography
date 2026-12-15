"""Hold the charge launch fixed and change the fork, field return, or comparison signs."""

from math import cos, sin

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from ..charged_tip import tip
from ..charged_words.words import group
from ..turn_pairs import many
from . import contacts, prediction, push, sweep


def delivery(label):
    cable = tip.cable(label)
    state = np.r_[tip.launch(), np.zeros(contacts.N, complex)]
    live = expm(-1j*contacts.release(label=label)) @ state
    return dict(label=label, ordinary=float(abs(cable.evolve(1)[1])**2),
                active=float(np.linalg.norm(live[len(state)//4:len(state)//2])**2))


def opposite(f):
    """Keep the original addition arm while reversing only the choice of return bias."""
    bad = contacts.release(f=f, reverse=False)
    spectrum = np.linalg.eigvalsh(bad)
    v = tip.cool(f=f)[0]
    x = np.r_[v, 0*v]
    y = np.r_[0*v, v]
    flags = push.pulse(f, reverse=False)
    return dict(field=f, addition=float(np.vdot(x, bad @ x).real),
                withdrawal=float(-np.vdot(y, bad @ y).real),
                negative=int(sum(spectrum < -1e-10)), banks=flags)


def exchange(f=0, hand=1):
    """An explicit 20 or 15 word register on the invariant spin, including the wrap."""
    q = np.kron(np.eye(6), push.spin(f, hand)[0][:, None])
    site = sweep.sites(f, 0.)
    h = q.conj().T @ site @ q
    outside = np.linalg.norm(site @ q-q @ h)
    field = tip.cable().electric[1]
    u = h+field*np.diag(np.tile(np.eye(3)[prediction.TARGET], 2))
    t = prediction.AFTER[1]

    def sequence(a, b):
        return expm(-1j*t*a) @ expm(-1j*prediction.ON*b) @ expm(-1j*prediction.FREE*a)

    records = []
    for ids in ((3, 4, 5), (0, 3, 4, 5)):
        k = len(ids)
        v = np.eye(6)[:, ids]
        target = abs(many.minors(sequence(h, u) @ v))**2
        results = []
        for ports in (None, (group().unit,)*3):
            y = sequence(many.lift(h, k, ports), many.lift(u, k, ports))
            p = abs(y @ many.minors(v))**2
            results.append(dict(law=p.tolist(), distance=float(sum(abs(target-p))/2)))
        records.append(dict(words=many.basis(6, k), predicted=target.tolist(),
                            active=results[0], idle=results[1]))
    return dict(field=f, hand=hand, wait=t, outside=float(outside), records=records)


def current(plate=push.ANGLE):
    """Local continuity on every input, including a reference and both spin flags."""
    h = sweep.sites(0, plate)
    right = (tip.I+sweep.hands())/2
    left = tip.I-right
    n = sweep.SIZE*sweep.N
    flows = []
    for i in range(sweep.SIZE):
        edge = np.zeros((sweep.SIZE,)*2)
        edge[(i+1) % sweep.SIZE, i] = 1
        q = 1j*RATE*(np.kron(edge, np.exp(-1j*plate)*right)
                     - np.kron(edge.T, np.exp(1j*plate)*left))
        flows.append(contacts.compare(q))
    errors = []
    for i in range(sweep.SIZE):
        here = np.tile(np.repeat(np.eye(sweep.SIZE)[i], sweep.N), 2)
        derivative = 1j*(h*here-h*here[:, None])
        errors.append(np.max(abs(derivative-flows[i-1]+flows[i])))
    uniform = np.kron(np.ones((sweep.SIZE, 1))/np.sqrt(sweep.SIZE), tip.I)
    embed = np.zeros((2*n, 2*contacts.N), complex)
    embed[:n, :contacts.N] = embed[n:, contacts.N:] = uniform
    signal = contacts.compare(sin(plate)*tip.I+1j*cos(plate)*contacts.axis(0))
    reader = embed.conj().T @ sum(flows) @ embed
    return dict(continuity=float(max(errors)), summed=float(np.linalg.norm(reader-RATE*signal)))


def offset(f):
    """Append one identical charged cut to every active seat but leave the store bare."""
    cable = tip.cable(f=-1)
    mu = float(cable.electric[1]-cable.electric[0])
    x = tip.cool(f=f)[0]
    h = contacts.release(f=f)
    a = np.r_[x, 0*x]
    b = np.r_[0*x, x]
    shifted = h+mu*contacts.I
    pair = [float(np.vdot(a, q @ a).real-np.vdot(b, q @ b).real)
            for q in (h, shifted)]
    moving = contacts.release((push.ANGLE, 0., 0.), f)
    original = expm(-1j*push.COUNTS*moving)
    changed = expm(-1j*push.COUNTS*(moving+mu*contacts.I))
    return dict(field=f, shift=mu, pair=pair,
                addition=float(np.vdot(a, shifted @ a).real),
                withdrawal=float(-np.vdot(b, shifted @ b).real),
                drift=float(np.linalg.norm(original-np.exp(1j*push.COUNTS*mu)*changed)))


def audit():
    return dict(current=current(), exchange=exchange(), reversal=[opposite(f) for f in push.FIELDS],
                offset=[offset(f) for f in push.FIELDS],
                delivery=[delivery(j) for j in (4, 5)])
