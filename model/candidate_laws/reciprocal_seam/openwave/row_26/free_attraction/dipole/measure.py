"""Calibrate an inertial position on an unbiased tree before the electric release."""

from functools import cache

import numpy as np

from .release import EDGES, material, swaps, CHARGE_THIRDS


def rotate(tags):
    """The signed rotation of the three antisymmetrized arms."""
    perm = np.array([0, 2, 3, 1, 6, 7, 8, 9, 4, 5])
    index = {tuple(w): i for i, w in enumerate(tags)}
    rotate = np.empty_like(tags)
    rotate[:, perm] = tags
    p = np.array([index[tuple(w)] for w in rotate])
    colours = perm[np.where(tags == 1)[1].reshape(-1, 3)]
    signs = np.prod(
        [np.sign(colours[:, b] - colours[:, a]) for a, b in ((0, 1), (0, 2), (1, 2))],
        axis=0,
    )
    assert np.array_equal(p[p[p]], np.arange(len(tags)))
    assert np.all(signs * signs[p] * signs[p[p]] == 1)
    return p, signs


class Line:
    """Store response coefficients in the unperturbed line, before selecting a source."""

    def __init__(self, mode, energies, maps, difference, a, b, hopping, charge):
        self.mode, self.energy = mode, float(energies[0])
        self.gain = np.einsum("ia,ib,ij->abj", mode, mode, charge, optimize=True)
        # Calibration from each stock exchange. A swap reverses both signed
        # differences, so the product is a joint observable with its parity.
        k = mode[a, :, None] * mode[b, None, :] * hopping[:, None, None]
        self.chi = np.einsum(
            "eab,ei,ej->abij", k, difference, difference, optimize=True
        )
        # Cross-check the calibration by the energy curvature of a phase pulse.
        residue = maps["H"] @ mode - mode * self.energy
        assert np.max(abs(residue)) < 1e-10
        for v, contraction in self.basis_checks():
            y = maps["coordinates"] * v[:, None]
            curvature = 2 * y.T @ (maps["H"] @ y - self.energy * y)
            assert np.max(abs(curvature - contraction)) < 1e-10

    def basis_checks(self):
        for i in range(self.mode.shape[1]):
            yield self.mode[:, i], self.chi[i, i]
        if self.mode.shape[1] == 2:
            yield self.mode.sum(axis=1) / np.sqrt(2), self.chi.sum(axis=(0, 1)) / 2


@cache
def instrument(medium=4, rate=1 / 18):
    """The ground multiplet and lowest isolated doublet of the whole free guide."""
    tags, f, _, _ = swaps(medium)
    h = material(medium, np.zeros(len(EDGES)), rate).tocsr()
    full = h.toarray()
    energy, modes = np.linalg.eigh(full)
    ground_dim = int(np.sum(energy < energy[0] + 1e-10))
    assert ground_dim == (1 if medium == 4 else 3)
    j = next(
        i
        for i in range(1, len(energy) - 2)
        if abs(energy[i + 1] - energy[i]) < 1e-10
        and min(energy[i] - energy[i - 1], energy[i + 2] - energy[i + 1]) > 1e-6
    )
    angular = modes[:, j : j + 2]
    p, s = rotate(tags)
    assert np.array_equal(full, full[np.ix_(p, p)] * s[:, None] * s[None, :])
    turned = s[:, None] * angular[p]
    assert np.max(abs(angular + turned + s[:, None] * turned[p])) < 1e-9
    assert np.max(abs(turned - angular @ (angular.T @ turned))) < 1e-9
    charge = np.asarray(CHARGE_THIRDS)[tags]
    # Coordinate functions are the mean charged-stock position and the
    # charge dipole, including all 840 placements, without a contiguity cut.
    coords = np.hstack([(tags != medium) / 4, charge])
    a, b = h.nonzero()
    keep = a != b
    a, b = a[keep], b[keep]
    delta = coords[b] - coords[a]
    hopping = -full[a, b]
    maps = dict(H=h, coordinates=coords)
    params = (maps, delta, a, b, hopping, charge)
    return dict(
        ground=Line(modes[:, :ground_dim], energy[:ground_dim], *params),
        doublet=Line(angular, energy[j : j + 2], *params),
        index=j,
        gap=min(energy[j] - energy[j - 1], energy[j + 2] - energy[j + 1]),
        coordinates=coords,
        charge=charge,
        f=f,
        H=h,
    )


def potential(incident):
    """Tree voltage reference at the centre, in the indicated oriented thirds."""
    phi = np.zeros(10)
    assert len(incident) == len(EDGES)
    for (i, j), value in zip(EDGES, incident, strict=True):
        phi[j] = phi[i] - value
    return phi


def settings(row, medium=4, rate=1 / 18):
    """A source only selects a direction by splitting the registered spectral line."""
    system = instrument(medium, rate)
    pos = np.column_stack((row["inward"], row["transverse"]))
    assert pos.shape == (10, 2) and np.linalg.norm(pos[0]) < 1e-10
    for a, b in EDGES:
        assert abs(np.linalg.norm(pos[a] - pos[b]) - 1 / np.sqrt(3)) < 1e-9
    # M maps the 20 local populations onto (X_in, X_transverse, D_in, D_transverse).
    M = np.kron(np.eye(2), pos)
    phi = 2 * rate * potential(row["flux"])
    g = np.r_[np.zeros(10), phi]
    assert (
        np.max(
            abs(
                system["charge"] @ phi
                - 2 * rate * system["f"] @ np.asarray(row["flux"])
            )
        )
        < 1e-10
    )
    line = system["doublet"]
    work = line.gain @ phi
    eigen, u = np.linalg.eigh(work)
    unresolved = np.eye(2) / 2
    lower, upper = (np.outer(v, v) for v in u.T)
    if eigen[1] - eigen[0] < 1e-12:
        lower = upper = unresolved
    dim = system["ground"].mode.shape[1]
    choices = {
        "lower": (line, lower),
        "upper": (line, upper),
        "unread": (line, unresolved),
        "ground": (system["ground"], np.eye(dim) / dim),
    }
    return system, M, g, choices


def analyze(M, g, line, density):
    chi = np.einsum("ab,abij->ij", density, line.chi)
    mobility = M.T @ chi @ M
    # All calibration entries are measured on the unforced line.
    # Require positive mobility and a convex position in every direction.
    assert np.linalg.eigvalsh(mobility)[0] > 1e-6
    A = mobility[:2, 2:] @ np.linalg.inv(mobility[2:, 2:])
    assert np.max(abs(A - A.T)) < 1e-8
    eigen = np.linalg.eigvalsh(A)
    assert min(eigen) > -1 / 12 and max(eigen) < 1 / 4
    B = np.hstack([np.eye(2), -A])
    calibrated = B @ mobility @ B.T
    acceleration = -M.T @ chi @ g
    change = B @ acceleration
    force = np.linalg.solve(calibrated, change)
    # Any uniform electric field couples only to D. Verify both independent axes.
    uniform = float(np.linalg.norm(B @ mobility[:, 2:]))
    assert uniform < 1e-11
    return dict(
        calibrated=float(change[0]),
        raw=float(acceleration[0]),
        polarization=float((A @ acceleration[2:])[0]),
        uniform=uniform,
        force=float(force[0]),
        work=float(np.sum(density * (line.gain @ g[10:]))),
        transverse=float(change[1]),
        mobility=calibrated.tolist(),
        polarimeter=A.tolist(),
    )


def detect(row, medium=4, rate=1 / 18):
    """Read the two split members, the unread doublet and the ground control.

    Here 'calibrated' is initial inward acceleration after removing the
    uniform electric response, not a determination of universal gravity.
    """
    _, M, g, choices = settings(row, medium, rate)
    return {name: analyze(M, g, *entry) for name, entry in choices.items()}
