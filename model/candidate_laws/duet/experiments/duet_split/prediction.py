"""Calculate the second receipt independently in the native three-vector frame."""

from math import exp, sqrt

import numpy as np

from model.candidate_laws.chime.ports import N
from model.candidate_laws.duet.candidate import BETA, GAMMA


def axes(p):
    """Negative helicity, axial, positive helicity for the direction p."""
    n = N[p]
    a = np.cross(n, [1, 0, 0])
    a /= np.linalg.norm(a)
    b = np.cross(n, a)
    return np.array([(a + 1j * b) / sqrt(2), n, (a - 1j * b) / sqrt(2)])


def rates(paid):
    q = (10 - paid) / 2
    return exp(-BETA * q), exp(-BETA * (q - 1))


def components(paid, delay, calibration=None, ports=(0, 5)):
    """A tick at home 6 follows zero or more waits. Sum every such history."""
    ground = N[1]
    incoming = axes(ports[0])[paid]
    low = (ground @ incoming) * ground
    high = incoming - low
    a, b = rates(paid) if calibration is None else calibration
    attenuation = sqrt(a * b) / (1 - sqrt((1 - a) * (1 - b)))
    x = sqrt(a) * (axes(ports[1]).conj() @ low)
    y = sqrt(b) * (axes(ports[1]).conj() @ high)
    return abs(x) ** 2 + abs(y) ** 2, 2 * x * y.conj() * attenuation**delay


def forecast(paid, delay, step=BETA, erased=False):
    """Include the ready mark required on the second load question itself."""
    base, cross = components(paid, delay)
    peer = exp(BETA * (GAMMA - 4))
    phase = 0 if erased else np.exp(1j * (delay + 1) * step)
    payments = peer * (base + (cross * phase).real)
    return np.append(payments, 1 - payments.sum())


def held(p):
    """Keep distinct receipts at the cheaper peer, its refusals and all waits."""
    refused, zero, one = exp(BETA / 2) * np.asarray(p[:3])
    return np.array([zero, one, refused, 1 - refused - zero - one])
