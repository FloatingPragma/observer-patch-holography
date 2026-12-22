"""Local three-register phase from heralded comparisons and supplied local adapters."""
from math import log10, pi

import numpy as np

from ...observer_metrology.mediated_exchange.instrument import maps, rotation, SYM, ANTI

I = np.eye(2)
H = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2)
Z = np.diag([1, -1])
S = np.diag([1., 1j])
T = np.diag([1., np.exp(1j*pi/4)])


def apply(vector, gate, *axes):
    wave = vector.reshape((2,)*5)
    dest = tuple(range(len(axes)))
    front = np.moveaxis(wave, axes, dest)
    front = (gate @ front.reshape(2**len(axes), -1)).reshape((2,)*5)
    return np.moveaxis(front, dest, axes).ravel()


def sharp(mutate):
    from scipy.optimize import brentq
    from ...observer_metrology.mediated_exchange.instrument import gap
    s = brentq(lambda x:3*gap(x)-pi/2, 0., np.sqrt(2), xtol=2e-15)
    u = rotation(s)
    vals, vec = np.linalg.eig(u)
    blank = vec[:, np.argmin(abs(vals-1))]
    mark = vec[:, np.argmin(np.angle(vals))]
    total = np.linalg.matrix_power(u, 3) if not mutate else np.eye(3)
    z = np.vdot(mark, total @ mark)
    branch = maps(1, (blank, mark, total, z), np.eye(3))[-1, -1][1][0]
    ret = branch[0, 0]
    if not mutate:
        np.testing.assert_allclose(branch/ret, SYM-1j*ANTI, atol=1e-13)
    return branch/ret, float(abs(ret)**2/81)


def cnot(wave, control, target, gate):
    wave = apply(wave, H, target)
    for _ in range(2):
        wave = apply(wave, gate, control, target)
        wave = apply(wave, Z, control)
    wave = apply(apply(wave, S, target), S, control)
    return apply(wave, H, target)


def toffoli(wave, a, b, dst, gate):
    wave = apply(wave, H, dst)
    for control, phase in ((b, T.conj()), (a, T), (b, T.conj()), (a, T)):
        wave = cnot(wave, control, dst, gate)
        wave = apply(wave, phase, dst)
    wave = apply(apply(wave, T, b), H, dst)
    wave = cnot(wave, a, b, gate)
    wave = apply(apply(wave, T, a), T.conj(), b)
    return cnot(wave, a, b, gate)


def local_test(mutate=False):
    gate, chance = sharp(mutate)
    ideal = float(max(np.angle(np.linalg.eigvals(rotation(np.sqrt(2.))))))
    phases = [ideal, -ideal, 0.]
    errors, leakage, samples = [], [], []
    rng = np.random.default_rng(319331)
    for phase in phases:
        data = []
        for word in range(8):
            v = np.eye(32)[:,4*word].astype(complex)
            for a, b, dst in ((0, 1, 3), (3, 2, 4)):
                v = toffoli(v, a, b, dst, gate)
            v = apply(v, np.diag([1., np.exp(1j*phase)]), 4)
            for a, b, dst in ((3, 2, 4), (0, 1, 3)):
                v = toffoli(v, a, b, dst, gate)
            data.append(v)
        op = np.array(data).T
        wanted = np.eye(32, dtype=complex)[:,::4]
        wanted[:, -1] *= np.exp(1j*phase)
        errors.append(float(np.linalg.norm(op-wanted, ord=2)))
        leakage.append(float(np.linalg.norm(np.delete(op, np.s_[::4], axis=0), ord=2)))
        n = 2**27
        # Independent material hands bypass the digital coincidence compilation.
        samples.append(dict(starts_per_single_hand_quadrature=n,
                            x_plus=int(rng.binomial(n, (1+np.cos(phase))/2)),
                            y_plus=int(rng.binomial(n, (1+np.sin(phase))/2))))
    return dict(three_hand_phases=phases, full_code_operator_errors=errors, blank_return_leakage=leakage,
                single_hand_counts=samples, partial_swaps_per_local_query=48,
                single_gate_success=chance, conditional_query_log10_acceptance=48*log10(chance),
                directly_observed_complete_queries=0)
