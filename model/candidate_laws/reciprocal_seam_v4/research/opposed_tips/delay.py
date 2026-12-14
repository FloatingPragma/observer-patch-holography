"""Select the low doublet by release times alone, starting from a sharp terminal."""

from math import floor, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..charged_tip import tip
from . import contacts, prediction, push

ROUNDS = 16


def window(f, measured):
    """Three full cycles of the measured field difference, in complete counts."""
    if f not in push.FIELDS:
        raise ValueError("Unbooked field")
    bounds = [floor(6*pi/((1+2*f/3)*d)) for d in measured]
    if min(bounds) < 2 or min(bounds) != max(bounds):
        raise ValueError("Calibrate the electric window more closely")
    return bounds[0]


def series(u, n):
    """Return U^n and the sum of all earlier powers, without resolving any line."""
    if n < 1:
        raise ValueError("Empty window")
    if n == 1:
        return u, np.eye(len(u))
    p, q = series(u, n//2)
    a, b = p @ p, q+p @ q
    return (a @ u, b+a) if n % 2 else (a, b)


def prepare(f, measured, *, bridge=True):
    """One sharp launch. The sum of the delay digits sets the active duration."""
    n = window(f, measured)
    h = contacts.release(f=f)[:contacts.N, :contacts.N]
    if not bridge:
        h = h-tip.parts(f=f)[1]
    _, total = series(expm(-1j*h), n)
    k = total/n
    v = np.eye(contacts.N)[:, 0]
    before = 1.
    loss = []
    for _ in range(ROUNDS):
        v = k @ v
        after = float(np.vdot(v, v).real)
        if not 0 < after <= before+1e-12:
            raise ValueError("Unphysical delay probability")
        loss.append(before-after)
        before = after
    return v/sqrt(after), dict(window=n, elapsed=ROUNDS*(n-1), kept=after, losses=loss)


def audit(f, measured):
    v, report = prepare(f, measured)
    x = tip.cool(f=f)[0]
    overlap = np.vdot(x, v)
    control = prepare(f, measured, bridge=False)[0]
    z = np.kron(np.eye(2), tip.spatial())
    # Only this audit uses the spectrum. Check every possible home slot at once.
    h = contacts.release(f=f)[:contacts.N, :contacts.N]
    e, u = np.linalg.eigh(h)
    n = report["window"]
    response = np.sinc(n*e/(2*pi))/np.sinc(e/(2*pi))
    gain = abs(response)**(2*ROUNDS)
    mass = abs(u[:contacts.N//2])**2
    ideal = mass @ gain
    outside = np.sqrt((mass[:, 2:] @ gain[2:])/ideal)
    timed = push.pulse(f, prepared=v)
    original = push.pulse(f)
    drifts = [np.max(abs(np.subtract(a["rates"], b["rates"])))
              for a, b in zip(timed, original, strict=True)]
    return dict(**report, field=f, outside=float(max(outside)),
                yield_error=float(np.max(abs(ideal-report["kept"]))),
                difference=float(np.linalg.norm(v-x*overlap)),
                spatial=float(np.linalg.norm(z.conj().T @ v)**2),
                no_bridge=float(np.linalg.norm(z.conj().T @ control)**2),
                rates=timed, drift=float(max(drifts)))


def replay():
    measured = prediction.colour()["field"]
    return [audit(f, measured) for f in push.FIELDS]
