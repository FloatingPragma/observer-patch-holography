"""Certify a rotation-order contrast on the four resolved charge channels."""

import json

import numpy as np

from .... import survey
from ....bulk import repeat
from ... import transport
from . import crossing, observe


def norm(matrix):
    """Normalized Hilbert-Schmidt norm."""
    return np.linalg.norm(matrix)/np.sqrt(len(matrix))


def normalize(matrix, error):
    scale = norm(matrix)
    if not np.isfinite(scale) or scale <= error:
        raise ValueError("Unresolved rotation channel")
    return matrix/scale, 2*error/scale


def decode(normals, records, pad=2*crossing.PAD):
    """Use the three observed transfer matrices in their shared basis."""
    contrasts = crossing.contrast(records)
    if contrasts.shape != (3, 4, 4, 2):
        raise ValueError("Incomplete matrix comparisons")
    k = contrasts[..., 0]+1j*contrasts[..., 1]
    even = (k+k.conj().transpose(0, 2, 1))/2
    traceless = even-np.trace(even, axis1=1, axis2=2)[:, None, None]*np.eye(4)/4
    error = 2*np.sqrt(2)*pad
    axes = []
    radii = []
    # The sign of each directional term is calibrated by a neutral front.
    for j in range(3):
        neutral = crossing.signal(j, np.zeros(2))
        orientation = np.sign((neutral[2]-neutral[3]).real)
        direction, width = normalize(orientation*traceless[j], error)
        axes.append(direction)
        radii.append(width)
    inverse = np.linalg.inv(normals)
    spatial = np.einsum("ij,jab->iab", inverse, axes)
    rest, uncertainty = normalize((k[0].conj().T-k[0])/(2j), error)
    return np.array([*spatial, rest]), np.r_[abs(inverse) @ radii, uncertainty]


def gap(matrices):
    """Smallest commutator singular value off the scalar matrices."""
    n = len(matrices[0])
    unit = np.eye(n)
    stack = np.vstack([np.kron(a, unit)-np.kron(unit, a.T) for a in matrices])
    values = np.linalg.svd(stack, compute_uv=False)
    if values[-1] > 1e-10 or values[-2] < 1e-10:
        raise ValueError("Ambiguous action in the commutant")
    return values[-2]


def bounded_order(matrices, radii):
    sigma = gap(matrices)
    witnesses = []
    estimates = []
    residuals = []
    for axis in (0, 1):
        rotation = np.kron(np.eye(2), -1j*transport.AXES[axis])
        errors = []
        for j, a in enumerate(matrices):
            sign = 1 if j in (axis, 3) else -1
            errors.append(norm(rotation @ a @ rotation.conj().T-sign*a))
        errors = np.array(errors)
        if max(errors-2*radii) > 0:
            raise ValueError("The spinor witness fails the records")
        residuals.append(errors)
        estimates.append(np.sqrt(2)*np.linalg.norm(errors+2*radii)/sigma)
        witnesses.append(rotation)
    x, y = witnesses
    if norm(x @ y+y @ x) > 1e-13:
        raise ValueError("Incorrect witness order")
    bound = sum(estimates)**2
    if bound >= 1:
        raise ValueError("Commuting turns not distinguished")
    return dict(gap=sigma, radii=radii, witness=residuals, distance=estimates,
                common_exit_upper=bound)


def run():
    data = survey.recover()
    homes = {}
    for i, home in enumerate(data.homes):
        pattern, _ = repeat.recover(data, i == 0)
        terms = crossing.emulator(pattern)
        normals = np.array([face["normal"] for face in crossing.faces(data, i == 0)])
        matrices = np.stack([observe.kernel(j, v, terms) for j, v in enumerate(normals)])
        rng = np.random.default_rng([2026120202, home, 34])
        hits = crossing.draw(rng, np.stack((matrices.real, matrices.imag), axis=-1))
        channels, radii = decode(normals, hits)
        result = bounded_order(channels, radii)
        # Losing one spatial channel leaves an exact nonscalar commutant
        # on the noiseless records. Check the first two axes and the rest term.
        ideal = np.stack((matrices.real, matrices.imag), axis=-1)
        ideal_hits = crossing.SHOTS*(1+ideal[..., None]*np.array([1., -1.]))/2
        full, _ = decode(normals, ideal_hits, 0.)
        rival = 1j*full[0] @ full[1] @ full[3]
        reduced = full[[0, 1, 3]]
        if (max(norm(rival @ x-x @ rival) for x in reduced) > 1e-10
                or abs(np.trace(rival)) > 1e-10 or abs(norm(rival)-1) > 1e-10):
            raise ValueError("Check the two-axis control")
        x, y = [np.kron(np.eye(2), -1j*s) for s in transport.AXES[:2]]
        changed = rival @ x
        if (norm(changed @ changed.conj().T-np.eye(4)) > 1e-10
                or norm(changed @ y-y @ changed) > 1e-10
                or norm(changed @ full[2] @ changed.conj().T+full[2]) < 1.99):
            raise ValueError("Check the commuting rival on the lost axis")
        homes[home] = dict(counts=hits, **result)
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                shots=crossing.SHOTS, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
