"""A second-ring discriminator between a repeated source and one prior rotation."""

from math import comb, exp, factorial, sqrt
import numpy as np

from ...source import check_chart
from ...research.free_records.box import cli
from ..joint_field import vacuum, flight, first
from .contact import prepare
from .rank import contrasts

STOPS = 5
RECEIVER = (6, 20)


def settings():
    c, sites, _, _, _, _, lift, rotation, e = vacuum.modes()
    a = sites[0]
    r = c.index[RECEIVER]
    k = first.bank(c)
    assert abs(k[r, a]) < 1e-13 and abs((k @ k)[r, a] + 2 / 135) < 1e-13
    f = np.stack([lift[[a, r]] * rotation**t for t in range(STOPS + 1)])
    response = [np.zeros(len(k)), -3 * k[:, a]]
    for _ in range(STOPS - 1):
        response.append(2 * response[-1] - k @ response[-1] - response[-2])
    h = np.array(response)[1:, r]
    h[0] = 0
    mat = np.array(
        [[h[i - j] if i >= j else 0 for j in range(STOPS - 1)] for i in range(1, STOPS)]
    )
    assert abs(h[1] + 2 / 45) < 1e-13
    mean = vacuum.bank(STOPS)[1]
    assert abs(mean[1, 0] - (e - k @ e)[a]) < 1e-12
    return k, a, mat, f, mean


def pulse(cap, f, mean):
    # Just one sampled electric component at each repeated contact.
    q, p = np.linalg.qr(f[:-1, 0].T)
    home = f[1:, 1] @ q.conj()
    v = np.zeros((comb(cap + STOPS, cap), 3, 2, 6), complex)
    v[0] = prepare()[:, None, :]
    out = []
    for t in range(STOPS):
        controls = np.stack((p[:, t], np.zeros(STOPS)))
        v, _, _ = flight.step(v, 0, mean[t], controls, cap)
        z = v[:, :, 0].reshape(len(v), -1)
        entry = z.conj() * (vacuum.field(home[t], cap) @ z)
        out.append(entry.real.reshape(len(v), 3, 6).sum(axis=(0, 1)))
    return np.stack(out)


def rotated(k, a, mat, f, mean):
    # D rotates about Y by a multiple of the mean of the two possible
    # next electric values on the active edge. Same rate and action convention.
    mid = mean[1, 0] + 1.5 * (1 - k[a, a])
    var = float(np.linalg.norm(f[1, 0]) ** 2)
    attenuation = exp(-var / (2 * 18**2))
    c = attenuation * np.cos(mid / 18)
    s = attenuation * np.sin(mid / 18)
    v = prepare()
    y = 2 * (v[0].conj() * v[1]).imag
    x = 2 * (v[0].conj() * v[1]).real
    z = abs(v[0]) ** 2 - abs(v[1]) ** 2
    held = (1 - c * z + s * x) / 2
    equivalent = np.tile(held, (STOPS - 1, 1))
    equivalent[1] += y / 2
    return np.vstack([np.zeros(6), mat @ equivalent])


def reports(y, mat):
    assert max(abs(y[0])) < 1e-12
    u = np.linalg.solve(mat, y[1:])
    return dict(
        **contrasts(y[1:3]),
        means=y.tolist(),
        inferred=u.tolist(),
        last_minus_first=(u[-1] - u[0]).tolist(),
    )


def read(mounted=False):
    source = check_chart(mounted)
    k, a, m, f, mu = settings()
    # Analytic occupation-cutoff allowance as in joint_field/ACTION.md
    radius = sum(np.linalg.norm(row) for row in f[:-1, 0]) / 18
    error = exp(radius**2 / 2) * radius**12 / sqrt(factorial(12))
    home_error = float(
        2
        * max(np.linalg.norm(row) for row in f[:, 1])
        * (radius + sqrt(1 + radius**2))
        * error
    )
    assert home_error < 0.00001
    moving = pulse(11, f, mu)
    np.testing.assert_allclose(moving, pulse(8, f, mu), atol=1e-10, rtol=0)
    fixed = rotated(k, a, m, f, mu)
    selector = np.array([-1.0, 0, 0, 1]) @ np.linalg.inv(m)
    return dict(
        manifest=source["manifest_sha256"],
        cutoff_error=home_error,
        receiver=list(RECEIVER),
        matrix=m.tolist(),
        selector=selector.tolist(),
        gain=float(np.linalg.norm(selector, ord=1)),
        joint=reports(moving, m),
        magnetic=reports(fixed, m),
    )


if __name__ == "__main__":
    cli(read, __file__)
