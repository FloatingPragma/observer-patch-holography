"""Compatible port instruments on an intact framed content, in its own chart.

The positive square root of each noisy port effect defines a comparison law.
The registered gateway is the sharp endpoint up to an outcome phase. Classical
noise applied *after* the registered read gives the same pointer law for every
input, and leaves the sharp measurement's disturbance at every strength.
"""
from numbers import Real

import numpy as np

from . import gateway_write, gateways, law, turns


def port_operations(species, strength):
    """One code-to-code operation per retained port, before the known chart exchange."""
    if species not in law.FRAMED or not isinstance(strength, Real) or isinstance(strength, (bool, np.bool_)):
        raise ValueError('expected a framed species and a real pointer strength')
    if not 0 <= strength <= 1:
        raise ValueError('pointer strength must be in [0, 1]')
    strength = float(strength)
    code = turns.code(species)
    m, d = code.shape
    rays = np.array([gateways.own(species, p) for p in range(m)])
    projectors = rays[:, :, None] * rays[:, None, :].conj()
    off = np.sqrt(1 - strength)
    on = np.sqrt(1 + (d - 1) * strength)
    return (off * np.eye(d) + (on - off) * projectors) / np.sqrt(m)


def optimal_fidelity(d, strength):
    """Maximum reference fidelity for these pointer effects and arbitrary local recovery."""
    return ((np.sqrt(1 + (d - 1) * strength) + (d - 1) * np.sqrt(1 - strength)) / d) ** 2


def _check(actual, target):
    np.testing.assert_allclose(actual, target, atol=1e-10, rtol=0, equal_nan=False)


def strength_audit():
    """Check all retained effects, all possible owned ports and the complete endpoint laws."""
    rows = {}
    for strength in (0, 0.25, 0.5, 0.75, 1):
        fixed = {}
        ends = []
        for species in law.FRAMED:
            code = turns.code(species)
            m, d = code.shape
            ops = port_operations(species, strength)
            sharp = code.conj()[:, :, None] * code[:, None, :]
            # Reported port conditional on the sharp port in the noisy-label control.
            confuse = (1 - strength) * np.ones((m, m)) / m + strength * np.eye(m)
            _check(ops.conj().transpose(0, 2, 1) @ ops, np.einsum('rq,qij->rij', confuse, sharp))
            _check(sum(sharp), np.eye(d))
            # All joint probabilities of input port, first label, and final port.
            rays = np.array([gateways.own(species, p) for p in range(m)])
            full = abs(np.einsum('ki,rij,pj->prk', code, ops, rays)) ** 2
            baseline = abs(rays @ code.T) ** 2
            noisy = np.einsum('pq,rq,qk->prk', baseline, confuse, baseline)
            _check(full.sum(axis=2), noisy.sum(axis=2))
            _check(full.sum(axis=(1, 2)), 1)
            end = full.sum(axis=1)
            gamma = ((np.sqrt(1 + (d - 1) * strength) - np.sqrt(1 - strength)) ** 2) / d
            _check(end, (1 - gamma) * baseline + gamma * baseline @ baseline)
            sharp_end = noisy.sum(axis=1)
            _check(sharp_end, baseline @ baseline)
            # Positive Choi remainder certifies the upper diamond bound. The
            # maximally entangled input gives the matching lower bound.
            vec = ops.reshape(m, d * d) / np.sqrt(d)
            choi = vec.T @ vec.conj()
            bell = np.eye(d).ravel() / np.sqrt(d)
            fidelity = optimal_fidelity(d, strength)
            _check(choi @ bell, fidelity * bell)
            if np.linalg.eigvalsh(choi - fidelity * np.outer(bell, bell)).min() < -1e-10:
                raise ArithmeticError('the Choi remainder is not positive')
            fixed[species.name] = round(float(fidelity), 9)
            ends.append((end, sharp_end))
        # A joint decoder is allowed even though the two first readers are local.
        pair = optimal_fidelity(3, strength) * optimal_fidelity(2, strength)
        first, second = ends
        tv = 0.5 * abs(np.kron(first[0], second[0]) - np.kron(first[1], second[1])).sum(axis=1)
        _check(tv, tv[0])
        rows[str(strength)] = {
            'best_reference_fidelity': {**fixed, 'a+b': round(float(pair), 9)},
            'joint_endpoint_tv_from_noisy_label_control': round(float(tv[0]), 9),
        }
    return rows


def split_pair_survival():
    """Two weak port instruments followed by two sharp reads in the common chart."""
    basis = turns.code(law.B)
    split = gateway_write.write_block(np.eye(2), 2, 0).reshape(2, 2)
    rays = np.array([gateways.own(law.B, p) for p in range(law.PORTS)])
    antipodes = np.argmin(abs(rays.conj() @ rays.T), axis=1)
    products = np.array([np.kron(ket, rays[q]) for ket, q in zip(rays, antipodes, strict=True)])
    separable_boundary = products.T @ products.conj() / len(products)
    boundary = np.sqrt(np.sqrt(3) / 2)
    rows = {}
    for label, s in (('0', 0), ('1/4', 0.25), ('1/2', 0.5), ('3/4', 0.75),
                     ('boundary-0.001', boundary - 0.001), ('boundary', boundary),
                     ('boundary+0.001', boundary + 0.001), ('1', 1)):
        ops = port_operations(law.B, s)
        branches = np.einsum('pai,ij,qbj->pqab', ops, split, ops)
        sharp = np.einsum('ra,sb,pqab->pqrs', basis, basis, branches)
        records = abs(sharp) ** 2
        _check(records.sum(), 1)
        weights = records.sum(axis=(2, 3))
        # A local 2x2 filter on each side multiplies the coefficient determinant
        # by both local determinants. For s<1 every branch has Schmidt rank 2.
        _check(abs(np.linalg.det(branches)), (1 - s**2) / 288)
        if s == 1:
            _check(records, gateway_write.split_pair_records(tuple(range(law.PORTS))))
        vectors = branches.reshape(-1, 4)
        mixed = (vectors.T @ vectors.conj()).reshape(2, 2, 2, 2)
        min_pt = np.linalg.eigvalsh(mixed.transpose(0, 3, 2, 1).reshape(4, 4))[0]
        visibility = ((1 + 2 * np.sqrt(1 - s**2)) / 3) ** 2
        singlet = split.reshape(4)
        _check(mixed.reshape(4, 4), visibility * np.outer(singlet, singlet.conj())
               + (1 - visibility) * np.eye(4) / 4)
        _check(min_pt, (1 - 3 * visibility) / 4)
        if label == 'boundary':
            _check(mixed.reshape(4, 4), separable_boundary)
        equal = np.trace(records.sum(axis=(0, 1)))
        _check(equal, (1 - visibility) / 12)
        supported = np.count_nonzero(weights > 1e-14)
        if supported != (132 if s == 1 else 144):
            raise ArithmeticError('unexpected first-port support for the split pair')
        rows[label] = {'positive_first_pairs': int(supported), 'sharp_coincidence': round(float(equal), 9),
                       'minimum_partial_transpose_eigenvalue': round(float(min_pt), 9) + 0.0}
    return rows
