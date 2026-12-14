"""Level 3, one contact. Entropy slopes of a pair of faces at fixed transverse cost."""

import json

import numpy as np
from scipy.linalg import expm_frechet
from scipy.special import roots_hermitenorm

from . import sphere_field as sf

PAIR = (40, 41)
NEIGHBOUR = (39, 40)
ARMS = (*sf.ARMS, "imag_plus", "imag_minus")


def reader(out, pair):
    """Rows Q, P−rZ and Z in canonical nonuniform modes, with c5 calibration."""
    root, v, nu = np.sqrt(out["area"]), out["axes"], out["omega"]
    signs = np.array([1, -1]) / np.sqrt(2)
    loc = list(pair)
    q = signs @ (v[loc] / root[loc, None])
    p = signs @ (v[loc] * root[loc, None])
    z = abs(signs) @ (v[loc] * root[loc, None])
    r = (p * nu) @ z / ((z * nu) @ z)
    p = p - r * z
    x, y, centre = (q / nu) @ q / 2, (p * nu) @ p / 2, (z * nu) @ z / 2
    m = np.sqrt(x * y)
    assert m > 0.5
    a = m * np.arctanh(0.5 / m)
    weights = np.array([a / x, a / y])
    zero = np.zeros_like(q)
    rows = np.block([[q, zero], [zero, p], [zero, z]])
    cal = dict(x=x, y=y, centre=centre, regression=r, symplectic=m)
    return rows, weights, cal


def first(out):
    """Linear response of the final modes to incident z,p and terminal T."""
    k, nu, b = out["eigenvalues"], out["omega"], out["active_sample"]
    f = b * np.sqrt(sf.KAPPA / (2 * nu))
    sigma = np.linalg.norm(f)
    u = f / sigma
    d = sf.J / np.sqrt(sf.KAPPA) * b / k
    cs, sn = 1 - sf.H**2 * k / 2, sf.H * nu
    q = np.column_stack([cs * u / np.sqrt(2 * nu), sn * u / np.sqrt(2 * nu), d])
    p = np.column_stack(
        [-sn * u * np.sqrt(nu / 2), cs * u * np.sqrt(nu / 2), -sf.H * k * d / 2]
    )
    return sigma, np.vstack([q, p])


def pulse(mu, sigma, g, degree):
    """Symmetric second moments as 2x2 effects on the incident launch."""
    x = np.array([[0, 1], [1, 0]])
    tip = np.diag([0, 1])
    gram = np.zeros((3, 3, 2, 2), complex)
    nodes, weights = roots_hermitenorm(degree)
    for z, w in zip(nodes, weights, strict=True):
        h = g * (np.eye(2) - x) + (9 + 6 * (mu + sigma * z)) / 108 * tip
        u, du = expm_frechet(-1j * h, -1j * (sigma / 18) * tip)
        # On the Gaussian wave function exp(−z²/4), p = −2i d/dz.
        mat = np.stack([z * u, 1j * (z * u - 2 * du), tip @ u])
        gram += np.einsum("aij,bik->abjk", mat.conj(), mat) * w / np.sqrt(2 * np.pi)
    gram[0, 0] -= np.eye(2)
    gram[1, 1] -= np.eye(2)
    return (gram + gram.swapaxes(0, 1)) / 2


def trials(mu, sigma, degree):
    effects = pulse(mu, sigma, sf.G, degree)
    held = pulse(mu, sigma, 0, degree)
    launches = np.array([[1, 0], [0, 1], [1, -1], [1, 1], [1, 1j], [1, -1j]], complex)
    launches[2:] /= np.sqrt(2)
    live = np.einsum("ai,bcij,aj->abc", launches.conj(), effects, launches).real
    parked = np.trace(held, axis1=2, axis2=3).real / 2
    return np.concatenate([live[:4], [live[:2].mean(axis=0), parked], live[4:]])


def response(out, mu, degree=24):
    sigma, mat = first(out)
    moments = trials(mu, sigma, degree)
    nu = out["omega"]
    h = mat.T @ (np.r_[nu**2, np.ones_like(nu)][:, None] * mat) / 2
    rates = {"energy": np.einsum("ij,aij->a", h, moments), "tip": moments[:, 2, 2]}
    calibration = {}
    for pair, label in [(PAIR, "pair"), (NEIGHBOUR, "near")]:
        rows, weights, cal = reader(out, pair)
        axes = rows @ mat
        diff = np.einsum("ij,ajk,ik->ai", axes, moments, axes)
        rates[label] = np.column_stack([diff, diff[:, :2] @ weights])
        calibration[label] = {**cal, "weights": weights.tolist()}
    return rates, calibration


def orthogonal(v):
    return np.array([v[1], -v[0]]) / np.linalg.norm(v)


def compare(rates):
    # Each row is a measured response. Columns are cos(phi), sin(phi).
    data = np.array([rates["energy"], rates["pair"][:, 3], rates["tip"]])
    panel = (data[:, [3, 6]] - data[:, [2, 7]]) / 2
    fixed = orthogonal(panel[0])
    same_tip = orthogonal(panel[2])
    w = (data[0, 5] - data[0, 4]) / (panel[0] @ same_tip)
    assert 0 < w < 1
    return dict(
        panel=panel.tolist(),
        equal_energy_phase=fixed.tolist(),
        positive=(data[:, 4] + panel @ fixed).tolist(),
        negative=(data[:, 4] - panel @ fixed).tolist(),
        charge_phase=same_tip.tolist(),
        fraction=w,
        active=(data[:, 4] + w * (panel @ same_tip)).tolist(),
        parked=data[:, 5].tolist(),
    )


def read():
    chart, link, base = sf.sphere_input.prepare()
    out, _ = sf.coordinates(chart, chart.index[link])
    rates, cal = response(out, base[out["active_index"]])
    return dict(
        source=sf.sphere_input.read(),
        pairs=[PAIR, NEIGHBOUR],
        reference=cal,
        arms=ARMS,
        columns=["delta_Q2", "delta_residual_P2", "delta_Z2", "slope"],
        first={key: v.tolist() for key, v in rates.items()},
        order=["energy", "slope", "tip"],
        comparisons=compare(rates),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
