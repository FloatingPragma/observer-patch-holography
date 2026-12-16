"""Check the first three-axis box by site occupations and a direct field solve."""

import numpy as np

from . import box, plane


def site_operators(side):
    n = side**3
    labels = np.arange(n).reshape((side,)*3)
    eye = np.eye(n)
    x, y, z = [eye[np.roll(labels, -1, axis=i).ravel()] for i in range(3)]
    depth = 2*eye-z-z.T
    adjacent = eye+x+y
    gram = np.block([[3*eye+depth, -adjacent], [-adjacent.T, 3*eye+depth]])
    source = np.vstack([eye-1/n, np.zeros_like(eye)])
    field = source.T @ np.linalg.pinv(gram, hermitian=True) @ source

    a = np.array([[0, 1], [1, 0]])
    b = np.array([[0, -1j], [1j, 0]])
    c = np.diag([1, -1])
    beta = np.kron(c, np.eye(2))
    current = np.zeros((4*n, 4*n), complex)
    for shift, scale, spin in (
        (x, 1/3, a/np.sqrt(6)+b/np.sqrt(2)),
        (y, 1/3, -a/np.sqrt(6)+b/np.sqrt(2)),
        (x @ y.T, 1/3, 2*a/np.sqrt(6)),
        (z, plane.C, c),
    ):
        current += scale*(np.kron(eye-(shift+shift.T)/2, beta)
                          + np.kron((shift-shift.T)/(2j), np.kron(a, spin)))
    return current, field


def direct(side, charge, ceiling):
    h, g = site_operators(side)
    n = len(g)
    value, vector = np.linalg.eigh(h)
    assert np.count_nonzero(abs(value) < 1e-10) == 4
    slots = [2, 3, 0, 1]
    vector[:, 2*n-2:2*n+2] = np.tile(np.eye(4)[:, slots], (n, 1))/np.sqrt(n)
    value[2*n-2:2*n+2] = 0.
    cut = 2*n+charge
    filled = vector[:, :cut]
    empty = vector[:, cut:]
    density = filled @ filled.conj().T
    mean = density.diagonal().real.reshape(n, 4).sum(axis=1)
    covariance = np.diag(mean)-(abs(density)**2).reshape(n, 4, n, 4).sum(axis=(1, 3))
    trial = plane.KAPPA*((mean-2) @ g @ (mean-2)+np.sum(g*covariance))

    # Off-diagonal one-body matrix elements. The mean is uniform.
    assert np.ptp(mean) < 1e-12
    exchange = -2*plane.KAPPA*np.kron(g, np.ones((4, 4)))*density
    single = empty.conj().T @ exchange @ filled
    energy = value[cut:, None]-value[None, :cut]
    off = energy > ceiling
    correction = (abs(single[off])**2/(energy[off]-ceiling)).sum()
    # Contract density changes in real space, one final orbital at a time.
    transitions = np.einsum("xfa,xfi->xai", empty.conj().reshape(n, 4, -1),
                            filled.reshape(n, 4, -1))
    for a, record in enumerate(transitions.transpose(1, 0, 2)):
        amplitudes = 2*plane.KAPPA*(record.T @ g @ transitions.reshape(n, -1))
        tensor = amplitudes.reshape(cut, empty.shape[1], cut)
        antisymmetric = tensor-tensor.transpose(2, 1, 0)
        costs = energy[a, :, None, None]+energy[None, :, :]
        keep = costs > ceiling
        correction += .25*(abs(antisymmetric[keep])**2/(costs[keep]-ceiling)).sum()
    return trial, correction


def test_three_dimensional_compression_and_resolvent_from_site_orbitals():
    proof = box.bounds((3, 3, 3), pad="0")
    values = {}
    for charge in (-1, 0, 1):
        trial, correction = direct(3, charge, float(proof["ceiling"]))
        predicted = proof["neutral_trial"]+abs(charge)*proof["linear"]
        assert abs(float(predicted)-trial) < 1e-11
        assert 0 < correction < float(proof["correction"])
        values[charge] = correction
    assert abs(values[-1]-values[1]) < 1e-12
    assert values[0] > values[1]
