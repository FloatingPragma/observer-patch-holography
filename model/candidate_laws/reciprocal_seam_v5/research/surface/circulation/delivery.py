"""Apparatus-relative work and a separate phase comparison on a reflected bank."""

import numpy as np
from scipy.linalg import expm

from ..dipole import pair
from ..dipole.return_path import LENGTH
from . import axes, motion, reflection

G = motion.RATE
SCALE = motion.WORK_PER_PHASE
TAU = motion.TAU
POWER = motion.POWER
LAG = 12
N = motion.N
RISK = motion.RISK


def phase(root, preload, charge=True):
    """Use a held reference. Offset the entire active evolution by the measured bridge work."""
    if preload not in (-3, 0, 3):
        raise ValueError("Uncalibrated preload")
    price = pair.bridge()[1+preload//3] if charge else 0.
    h = motion.generator(np.zeros(6), root, charge).real+np.eye(12)*price/SCALE
    u = expm((-1j*TAU)*h)
    average = (2*np.eye(12)+u+u.conj().T)/4
    signal = (np.linalg.matrix_power(u, LAG) @ np.linalg.matrix_power(average, POWER))[root, root]
    rng = np.random.default_rng([2026120113, 77, root, preload+3, int(charge)])
    signs = np.array([signal.real, signal.imag])
    x, y = 2*rng.binomial(N, (1+signs)/2)/N-1
    sample = x+1j*y
    offset = price/SCALE
    gap = G*(5-np.sqrt(5))+offset
    top = 10*G+3*motion.DRESS+offset
    tail = max(abs(np.cos(TAU*gap/2)), abs(np.cos(TAU*top/2)))**(2*POWER)
    error = np.sqrt(2)*(np.sqrt(2*np.log(2/RISK)/N)+2e-11)+tail
    stop = TAU*LAG
    if abs(sample) <= error:
        raise ArithmeticError("Lost fringe")
    angle = np.arcsin(error/abs(sample))
    if (abs(offset)+1.5*motion.DRESS)*stop+2*angle >= np.pi:
        raise ArithmeticError("Possible alias")
    gross = -np.angle(sample)*SCALE/stop
    return dict(preload=preload, bridge=price, gross=float(gross),
                net=float(gross-price), radius=float(SCALE*angle/stop),
                contrast=float(abs(sample)))


def work(bank):
    """Sample electric and exchange meters on separate ensembles. Count failed filters."""
    root = bank.root
    charge = bank.charge
    rng = np.random.default_rng([2026120113, 78, root, int(charge)])
    h = motion.generator(np.zeros(6), root, charge).real
    u = expm((-1j*TAU)*h)
    initial = np.eye(12)[root]
    passed = np.linalg.matrix_power((np.eye(12)+u)/2, POWER) @ initial
    p = float(np.vdot(passed, passed).real)
    if not 0 < p < 1:
        raise ArithmeticError("No comparison group")
    psi = bank.lift(passed/np.sqrt(p))
    field = charge*LENGTH[root, bank.port]/2
    exchange = abs(psi[bank.left]-psi[bank.right])**2
    energy = float(np.vdot(psi, bank.h @ psi).real*SCALE)
    electric = float(field @ (abs(psi)**2))
    minus = float(exchange.sum()/60)
    if abs(energy-electric-60*G*SCALE*minus) > 1e-10:
        raise ArithmeticError("Work sum")
    # Independent check of the discarded branches using their spectral weights.
    values, vectors = np.linalg.eigh(h)
    weight = (1-np.cos(TAU*values/2)**(2*POWER))*vectors[root]**2
    failed = float(weight @ values*SCALE/weight.sum())
    switch = float(SCALE*initial @ h @ initial)
    if abs(p*energy+(1-p)*failed-switch) > 1e-9:
        raise ArithmeticError("Unpaid switch")
    accepted = rng.binomial(N, p, size=2)
    if min(accepted) == 0:
        raise ArithmeticError("No successful preparations")
    freq = np.bincount(LENGTH[root, bank.port], weights=abs(psi)**2)
    ports = rng.multinomial(int(accepted[0]), freq/freq.sum())
    reading = charge*(ports @ np.arange(4))/(2*accepted[0])
    clicks = rng.binomial(int(accepted[1]), minus)
    kinetic = 60*G*SCALE*clicks/accepted[1]
    tol = np.sqrt(np.log(2/RISK)/(2*accepted))
    radius = 1.5*tol[0]+60*G*SCALE*tol[1]+1e-9
    return dict(accepted=accepted.tolist(), chance=p, switch=switch, rejected=failed,
                electric=float(reading), exchange=float(kinetic), work=float(reading+kinetic),
                radius=float(radius), prediction=energy)


def detour(root):
    """Keep the same ports and pointer, add one disjoint face current away from the mouth."""
    cost = []
    for i in range(12):
        path = axes.PATHS[root, i][0]
        if i != root:
            face = next(j for j, f in enumerate(axes.BOUNDARY)
                        if not np.any(f*axes.route(path)))
            a, b, c = axes.TRIANGLES[face]
            tail = axes.PATHS[root, a][0]
            path = tail+(b, c)+tail[::-1]+path[1:]
        record, paid = axes.transport(path, np.zeros(30, dtype=int))
        zero, back = axes.transport(path[::-1], record)
        if np.any(zero) or paid != [-x for x in back[::-1]]:
            raise ArithmeticError("Detour cannot be unwound")
        cost.append(sum(paid))
    h = motion.generator(np.zeros(6), root, False).real
    spectrum = np.linalg.eigvalsh(SCALE*h+np.diag(cost))
    return np.array(cost), float(spectrum[0])


if __name__ == "__main__":
    for port in motion.ROOTS:
        print("extra circuit", detour(port))
        for charged in (True, False):
            trial = reflection.build(1, root=port, charge=charged)
            print(port, charged, work(trial))
            for f in ((-3, 0, 3) if charged else (0,)):
                print(phase(port, f, charged))
