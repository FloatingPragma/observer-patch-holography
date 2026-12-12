"""Open the same coherent shield in the freely propagating optical experiment."""

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct.beam import (
    history,
)
from . import motion as m

H, K, C = 1 / 3, 18, m.MESH.C
GAMMA, AREA = 1.5, np.sqrt(3) / 2


def incidence():
    faces = []
    for route in m.ROUTES:
        for u, v in zip(route[:-1], route[1:], strict=True):
            sides = {}
            for i, z in enumerate(m.MESH.V):
                x, y = np.subtract(u, z)
                if x % 3 or y % 3:
                    continue
                for sign in (-1, 1):
                    if np.array_equal((x, y) + m.MESH.V[(i + sign) % 6], v):
                        sides[sign] = x // 3, y // 3
            faces.append([sides[1], sides[-1]])
    return np.array(faces)


def disk(s):
    u, v = np.ogrid[-2 * s : 2 * s + 1, -2 * s : 2 * s + 1]
    return np.sqrt(K) * np.maximum(0, 1 - (u * u + u * v + v * v) / s**2) ** 3.5


def stream(z, n, centres):
    # chi=H_face^+ B, the scalar whose differences give the phase of each hop.
    # A difference across the two faces removes the harmonic constant.
    return history(-H * z, n, centres)


def geometry():
    faces = incidence() @ m.MESH.B
    normal = m.MESH.U[1] @ m.MESH.B
    dual = faces[:, 0] - faces[:, 1]
    offset = faces.mean(axis=1)
    proj = dual @ normal
    radial = offset @ normal
    tilt = np.sum(dual * offset, axis=1) - proj * radial
    charge = np.repeat(m.CHARGE, 2)
    square = charge**2 * proj**2
    diff = charge**2 * (2 * proj * tilt - radial * proj**2)
    return square, diff


def scale(z):
    return AREA * np.sum(z * z) / (8 * np.pi * C * GAMMA * K * K)


def survey(z, chi, radius, coeff, mu, orders):
    # Rows are ages. Each column is a forward step of a specific stock.
    angles = np.diff(chi, axis=2)[:, :, 0] * np.repeat(m.CHARGE, 2) / K
    contrast = 2 * np.sin(angles / 2) ** 2
    matrix = coeff.mean(axis=1)
    out = mu * contrast @ matrix.T
    summed = out.sum(axis=0)
    all_orders = mu * contrast.sum(axis=0) @ coeff.reshape(-1, 32).T
    square, diff = geometry()
    np.testing.assert_allclose(matrix @ square, 0, atol=1e-12)
    prediction = mu * scale(z) * (matrix @ diff) / radius**2
    choices = np.array([60, np.argmin(prediction), np.argmax(prediction)])
    return dict(
        radius=radius,
        ages=len(chi),
        unpaired_range=[all_orders.min(), all_orders.max()],
        signs=[int((summed < 0).sum()), int((summed > 0).sum())],
        largest_gradient_error=float(
            np.max(abs(summed - prediction)) / np.max(abs(prediction))
        ),
        examples=[
            dict(
                order=list(orders[i]),
                summed=summed[i],
                per_trial=summed[i] / len(chi),
                fixed_first=out[0, i],
                fixed_front=out[round(radius / C), i],
                fixed_last=out[-1, i],
                min_age=out[:, i].min(),
                max_age=out[:, i].max(),
                estimate=prediction[i],
            )
            for i in choices
        ],
        contact_sum=contrast.sum(axis=0).tolist(),
    )


def run():
    orders, coeff, prices = m.paths_and_costs()
    G = m.MESH.grid(1024)[1]
    f, w = m.calibration(G)
    costs = np.array(
        [w * (17 * e + o @ (f**-2) - 32) for pair in prices for e, o in pair]
    ).reshape(-1, 2)
    np.testing.assert_allclose(costs[:, 0], costs[:, 1], atol=1e-12)
    mu = w / 32
    trials = []
    radii = np.array([96, 120, 128, 160])
    centres = incidence()[None, :, :, :] + radii[:, None, None, None] * m.MESH.U[1]
    for s in (9, 15):
        z = disk(s)
        energy = (
            H
            / (2 * K)
            * np.sum(
                z * (6 * z - sum(np.roll(z, tuple(d), axis=(0, 1)) for d in m.MESH.U))
            )
        )
        data = stream(z, 512, centres)
        for k, r in enumerate(radii):
            test = survey(
                z, data[: 385 if k < 2 else 513, k], int(r), coeff, mu, orders
            )
            test.update(width=s, work=energy, scale=scale(z))
            trials.append(test)
    return dict(mobility=mu, trials=trials)


if __name__ == "__main__":
    m.save(run(), "radiation.json")
