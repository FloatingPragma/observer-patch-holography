"""Held disk comparison, direct first-order field update and all placement orders."""

import numpy as np

from . import joint as j, motion as m, radiation as a


def arrival(s, r):
    # Period 640 agrees with 1024 on this cone. E=Cz, B=flux, raw units.
    width = 640
    assert width > 4 * r + r + 2 * s + 8
    disk = a.disk(s)
    z = np.zeros((width, width))
    axis = np.arange(-2 * s, 2 * s + 1)
    z[np.ix_(axis, axis)] = disk
    b = np.zeros_like(z)
    i, k = (a.incidence() + [0, r]).T
    table = []
    for t in range(4 * r + 1):
        angle = b[i, k].T / a.K
        table.append((1 - np.cos(j.Q[:, None] * angle)).mean(axis=1))
        b -= a.H * (6 * z - sum(np.roll(z, tuple(d), axis=(0, 1)) for d in m.MESH.U))
        z += a.H * b
    return np.array(table)


def run():
    r, s = 112, 12
    lens = j.light
    _, calibration = j.prep()
    mu = calibration["mobility"]
    moments = np.array(calibration["moments"])
    gain = (
        -2
        * lens.K
        * lens.BETA
        * mu
        * moments
        / (lens.C * lens.GAIN * lens.W**4 * lens.V ** (lens.W**2))
    )
    energy, read = j.via_pilot(s, r)
    predicted = gain * read["theta"]

    # Sum all contributions only after the independent optical prediction.
    orders, coeff, _ = m.paths_and_costs()
    shifts = arrival(s, r)
    actual = (
        (mu * shifts @ coeff.reshape(240, 32).T).sum(axis=0).reshape(-1, 2).mean(axis=1)
    )
    f = calibration["first_fraction"]
    x, y = [orders.index(v) for v in j.CONTROL]
    observed = np.array([actual.mean(), f * actual[x] + (1 - f) * actual[y]])
    return dict(
        width=s,
        radius=r,
        ages=4 * r + 1,
        work=energy,
        tilt=read["theta"],
        delay=read["delay"][0],
        gain=gain.tolist(),
        predicted=predicted.tolist(),
        observed=observed.tolist(),
        relative_error=(observed / predicted - 1).tolist(),
        outward_orders=int(np.count_nonzero(actual > 0)),
    )


if __name__ == "__main__":
    m.save(run(), "held.json")
