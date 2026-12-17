"""Copy one compatible list of simulated angular readings to two observers."""

import json

import numpy as np

from .sky import channels

STEP = 1 / 256
BETA = 0.6
GAMMA = 1 / np.sqrt(1 - BETA**2)


def basis(n, axis):
    # A and B define their transverse bases independently.
    e = np.cross(n, axis)
    e /= np.linalg.norm(e, axis=-1)[:, None]
    return np.stack([e, np.cross(n, e)], axis=1)


def frames(order):
    w, rays = channels(order)
    n = rays[:, 1:]
    a = basis(n, [0, 0, 1])
    # A predicts B's 03 reading from A's 03 and 13 comparisons.
    f03 = a[:, :, 2]
    f13 = n[:, None, 0] * a[:, :, 2] - n[:, None, 2] * a[:, :, 0]
    predicted = np.sqrt(w[:, None]) * GAMMA * (f03 - BETA * f13)

    # B recomputes the aberrated directions, polarizations and angular weights.
    d = GAMMA * (1 - BETA * n[:, 0])
    nb = n.copy()
    nb[:, 0] = GAMMA * (n[:, 0] - BETA)
    nb /= d[:, None]
    b = basis(nb, [0, 1, 0])
    e = a.copy()
    e[:, :, 0] *= GAMMA
    e += GAMMA * BETA * a[:, :, :1] * nb[:, None, :]
    mixing = b @ e.transpose(0, 2, 1)
    weights = np.sqrt(w / d**2)[:, None] * b[:, :, 2]
    # The delay aperture is normalized to unit integral and shrinks by D.
    translated = np.einsum("ib,iba->ia", weights, mixing) * d[:, None] ** 2
    return predicted / (4 * np.pi**1.5), translated / (4 * np.pi**1.5)


def compare(records, order):
    predicted, translated = frames(order)
    values = STEP * np.asarray(records)
    if values.shape != predicted.shape:
        raise ValueError("Need one pair of pointer readings at each bearing")
    return {
        "predicted_by_a": float(np.sum(predicted * values)),
        "recovered_by_b": float(np.sum(translated * values)),
        "rounding_bound": float(STEP / 2 * np.sum(abs(predicted))),
        "wrong_origin": float(np.sum(translated * np.roll(values, 1, axis=0))),
    }


def run():
    order = 3
    w, _ = channels(order)
    # A single real quadrature per independent current. The Fourier aperture
    # exp(-|k|/2) gives the derivative variance integral k^3 exp(-k) dk = 6.
    signals = np.random.default_rng(17).normal(0, np.sqrt(6), (len(w), 2))
    records = np.rint(signals / STEP).astype(int)
    return {
        "order": order,
        "step": STEP,
        "beta": BETA,
        "records": records.tolist(),
        **compare(records, order),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
