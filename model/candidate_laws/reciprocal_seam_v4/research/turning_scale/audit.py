"""Check recovered charge, outlet exchange, intermediate work and the reference cell."""

from math import sin

import numpy as np
from scipy.linalg import block_diag, expm

from ... import cell
from ...dynamics import PHASE_DENOMINATOR, RATE
from ..two_lane import counts, exchange, guide, identity
from . import frame, meter

KICK = np.array([1, 2, 0])


def checks(filled, case, rng):
    impulse = frame.flight(KICK, 3)
    reverse = frame.reversal() @ frame.flight(-KICK, 3) @ frame.reversal()
    z = identity.sense(0)
    signal = sin(identity.DELAY*(identity.sense(frame.Q)-z))
    faces = [guide.loop(face, frame.Q).real for face in guide.triangles()]
    records, port_test = [], []
    for blank in (True, False):
        before = filled.copy()
        if not blank:
            before[0] = meter.exchange(filled, case)[:4, :4]
        after = np.stack([guide.apply(rho, frame.flight(k+KICK, 3))
                          for k, rho in zip(frame.GRID, before, strict=True)])
        # A uniformly selected address has the mean of the diagonal momentum blocks.
        p = after.mean(axis=0).diagonal().real
        records.append(dict(occupancy=counts.draw(rng, p.mean()),
                            field=[counts.draw(rng, (1+signal*w)/2) for w in p],
                            faces=[counts.draw(rng, 1+p.mean()*(w-1)/2) for w in faces]))
        if np.linalg.norm(impulse @ before[0] @ impulse.conj().T-after[0]) > 1e-12:
            raise ValueError("Wrong launch channel")
        bank = int(case == "remove")
        v = reverse.conj().T @ frame.port(bank)
        probability = np.vdot(v, after[0] @ v).real
        port_test.append([counts.draw(rng, exchange.fringe(probability, bank, graded=g, repeat=r))
                          for g, r in ((True, False), (False, False), (True, True))])
    return records, port_test


def charge(records, unit):
    report = identity.read(records, unit)
    # The four seat means each include a spatial average over 64 addresses.
    for name in ("change", "delivered"):
        report[name] = [frame.CELLS*x for x in report[name]]
    return report


def controller(filled, case, depth):
    """Measure changes of generator on the only affected five active ports."""
    h = frame.block(meter.REST)+depth*frame.Q**2/PHASE_DENOMINATOR*frame.I
    active = block_diag(h, 7*frame.G)
    v = meter.ports(case)
    contact = RATE*v @ (np.eye(2)-guide.X) @ v.conj().T
    parked = 7*frame.G*np.eye(5)
    before = meter.start(filled, case)
    during = guide.apply(before, expm(-2j*contact))
    delta = contact+parked-active
    return [float(np.trace(delta @ a).real) for a in (before, -during)]


def columns(t, *, hold):
    """One zero-wave extra stock in each registered column, live or held."""
    h = frame.block(meter.REST)-7*frame.G*frame.I
    spin = frame.port(0)
    out = []
    for label, q in zip(cell.LABELS, cell.Q, strict=True):
        _, cost = cell.reference(label)
        live = RATE*(np.eye(2)-guide.X)
        live += np.diag([0, q*q/PHASE_DENOMINATOR])
        live += np.eye(2)*np.dot(cost, cost)/PHASE_DENOMINATOR
        if label == 5:
            both = np.kron(live, frame.I)+np.kron(np.eye(2), h)
            y = (expm(-1j*t*both) @ np.r_[spin, 0*spin]).reshape(2, 4)
        else:
            held = expm(-1j*t*h) @ spin if hold else spin
            y = np.outer(expm(-1j*t*live)[:, 0], held)
        out.append(y)
    return np.array(out).transpose(1, 2, 0)


def reference(t):
    old = cell.route(t)[:, None, :]*frame.port(0)[None, :, None]
    target = np.exp(-1j*t*frame.G)*old
    return dict(correct=float(np.linalg.norm(columns(t, hold=True)-target)),
                missed=float(np.linalg.norm(columns(t, hold=False)-target)),
                visibility=float(abs(np.vdot(old, columns(t, hold=False))/5)**2))
