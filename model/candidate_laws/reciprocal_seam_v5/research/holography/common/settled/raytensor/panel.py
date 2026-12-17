"""V5 holographic World. Four signed pilots and the exact cubic transition."""

from fractions import Fraction as F
from itertools import permutations, product
from math import pi

import numpy as np

from ..scatter import path, phase, shells
from ..sky import sky
from ..skyboost import compare, filters, interval
from ..skywalk import kernel

CODES = (
    (1869, 1795, 1162, 67, 838),
    (385, 1373, 1682, 1205, 1570),
    (1408, 947, 801, 229, 122),
    (1658, 1529, 114, 969, 827),
)
REPS = ((0, 0, 0), (3, 3, 11), (5, 5, 11), (7, 7, 7))
R = 3 / 4
RHO = F(1, 28)
ATTENUATION = 12 * RHO / (3 * (1 - RHO))
AREA = 8 / (45 * pi) * np.sqrt(1 - R**2) * R**4


def settings():
    standard = list(filters.survey(True))
    xy = standard[7]
    held = filters.Filter(
        filters.simplify("00" + xy.code + "00"), 4, (1, -1, 0), xy.denominator
    )
    result = [*standard, held]
    assert all(filters.certify(f) for f in result)
    return result


def design():
    nodes = []
    moments = []
    for rep in REPS:
        orb = sorted(
            {
                tuple(s * t for s, t in zip(sign, p, strict=True))
                for p in permutations(rep)
                for sign in product((-1, 1), repeat=3)
            }
        )
        nodes.append(np.array(orb) / 16)
        rr = sum(F(i, 16) ** 2 for i in rep)
        moments.append([F(1), rr, rr**2, sum(F(i, 16) ** 4 for i in rep)])
    target = np.array([1, F(1, 2), F(5, 16), F(3, 16)], dtype=object)
    masses = interval.inverse(np.array(moments, dtype=object).T) @ target
    assert min(masses) > 0 and all(masses @ np.array(moments, dtype=object) == target)
    w = np.repeat(
        [float(p / len(v)) for p, v in zip(masses, nodes, strict=True)],
        list(map(len, nodes)),
    )
    return np.vstack(nodes), w, masses


def native():
    phase.setup()
    x = path.prepare()
    data = []
    for sequence, rep in zip(CODES, REPS, strict=True):
        code = phase.word(sequence)
        state = phase.raw(code) @ x
        means = []
        for axis in sky.AXES:
            out = phase.raw(path.analyze(axis)) @ state
            p = np.abs(out) ** 2
            means.append(p[:4].sum() - p[4:].sum())
        kernel.close(means, shells.angular(kernel.point(code)[None])[0])
        kernel.close(sorted(map(abs, means)), np.array(rep) / 16)
        data.append(
            {
                "codes": list(sequence),
                "visits": len(code),
                "signed_sixteenths": np.rint(16 * np.array(means)).astype(int).tolist(),
            }
        )
    return data


def illumination(mixed):
    # Y sign, loop and its reverse with a rail swap. Two heralds before the offer.
    loop = (3, 4, 3, 3, 3)
    rev = tuple(j for j in reversed(loop) for _ in range(3))
    a = sky.product(loop)[2:4, 2:4]
    b = sky.product((2, 2) + rev + (2, 2))[2:4, 2:4]
    inputs = sky.product((2,))[2:4, 2:4]
    pair = b @ a @ inputs
    compare.close(pair.conj().T @ pair, 5 / 8 * sky.EYE)
    return (pair * ([0.5, 0.5] if mixed else [1, 0])) @ pair.conj().T / (5 / 8)


def observe(f, mixed):
    packet = illumination(mixed)
    gate, miss = compare.native(f.code, 2)
    lost = compare.probs(miss, packet).sum()
    passed = gate @ packet @ gate.conj().T
    signs = []
    for axis in sky.AXES:
        probes = sky.effects(True, axis)
        probs = np.einsum("ijk,kj->i", probes, passed).real
        compare.close(probs.sum() + lost, 1)
        signs.append(probs[0] - probs[1])
    # The certified filters have Gaussian-integer numerators and denominators
    # dividing 16. The two prepared matrices have denominator 10. Recover
    # that rational lattice before large multinomial draws on different BLAS.
    native = np.array([1 - lost, *signs])
    rates = np.rint(10240 * native) / 10240
    compare.close(native, rates)
    return rates[0], rates[1:]


def transition(u, v, w):
    k = kernel.gate(u @ v.T, np.outer(kernel.clock(u), kernel.clock(v)), 3)
    q = k * (w / kernel.clock(v))[None, :]
    return q / q.sum(axis=1, keepdims=True)


def visit(v, w):
    q = transition(v, v, w)
    kernel.close(q.sum(axis=1), np.ones(len(v)))
    kernel.close(w @ q, w)
    kernel.close(q * w[:, None], q.T * w[None, :])
    kernel.close(
        q @ (np.sum(v * v, axis=1) - 0.5), float(RHO) * (np.sum(v * v, axis=1) - 0.5)
    )
    return np.linalg.solve(np.eye(len(v)) - q + w[None, :], np.eye(len(v)))


def probe(u, v, w, green):
    return 16 / (3 * pi) * (transition(u, v, w) - w) @ green


def radius_filter(v, w):
    # Evaluate the entire post-launch visit sum at zero and six new bearings.
    directions = np.vstack([np.eye(3), -np.eye(3)])
    hats = probe(np.vstack([np.zeros(3), directions * R]), v, w, visit(v, w))
    grad = (hats[0] - hats[1:].mean(axis=0)) / R**2
    return (2 / 5) * np.sqrt(1 - R**2) * R**4 * grad / (AREA * float(ATTENUATION))


def decoder():
    model = [f.normal for f in settings()]
    mat = np.array(
        [[u[i] * u[j] * (1 + (i != j)) for i, j in interval.MONOMIALS] for u in model],
        dtype=object,
    )
    tab = interval.inverse(mat[:10])
    assert (tab @ mat[:10] == np.eye(10)).all()
    return np.asarray(tab, float), np.asarray(mat[-1], float)
