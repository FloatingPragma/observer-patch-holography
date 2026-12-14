"""Moving/compact controls on the neutral ordered family. Only the derivative varies the gate."""

import numpy as np
import sympy as s
from ...research.strings.study import phases
from ...research.tie_price.study import prices


def test_ordered_pair_identities_and_normalisation():
    c, h = s.symbols("c h")
    i = s.I
    a = 1 / (1 + i * c)
    b = 1 - a

    def w(x):
        return (x - 1 - i * c) / x

    def mu(x):
        return (x - 1) / x

    def nu(x):
        return (x - i * c) / x

    for residual in [
        a + b * w(h) - nu(h),
        b + a * w(h) - mu(h),
        w(h + 1) - nu(h) * mu(h + 1),
        a - b - (1 - i * c) / (1 + i * c),
    ]:
        assert s.cancel(residual) == 0


def test_fixed_angle_action_and_flux():
    n, t, c = s.symbols("n t c", real=True, positive=True)
    a = 2 * n / (n**2 / 4 + t**2)
    b = 2 * n / (n**2 / 4 + (t - c) ** 2)
    q = (a + b) / 2
    p = (b - a) / 2
    h = -n / 2 + s.I * t
    z = h * (h - s.I * c) / ((h + n) * (h + n - s.I * c))
    phase = (h / (h + n)) ** 2 / z
    kt = s.cancel(-s.I * z.diff(t) / z)
    kc = s.cancel(-s.I * z.diff(c) / z)
    et = s.cancel(s.I * phase.diff(t) / phase)
    ec = s.cancel(s.I * phase.diff(c) / phase)
    assert all(s.cancel(x) == 0 for x in (kt + q, kc - b / 2, et + p, ec - b / 2))
    action = s.cancel(ec - et * kc / kt)
    assert s.cancel(action - a * b / (a + b)) == 0
    assert s.cancel(q * (q - 2 * action) - p**2) == 0
    assert s.cancel(q**2 - p**2 - a * b) == 0
    assert s.cancel(p / q - et / kt) == 0
    # Rate interpolation c=tan(theta/2) gives dc/dtheta=1 only at the registered turn.
    theta = s.Symbol("theta")
    assert s.diff(s.tan(theta / 2), theta).subs(theta, s.pi / 2) == 1


def test_same_inventory_and_small_speed():
    for n in [1, 2, 3, 9]:
        t = (1 + np.sqrt(1 + n * n)) / 2
        for u in (0.5, t, 1 - t, 1.75):
            b, a = prices(n, u)
            q = (a + b) / 2
            p = (b - a) / 2
            velocity = (2 * u - 1) / (n * n / 2 + u * u + (u - 1) ** 2)
            assert abs(p / q - velocity) < 1e-14

            def multipliers(x):
                z, _, w = phases(n, x)
                return z, w

            # Short complex ratios avoid a branch choice at cell phase pi.
            z0, w0 = multipliers(u - 0.00001)
            z1, w1 = multipliers(u + 0.00001)
            assert abs(velocity + np.angle(w1 / w0) / np.angle(z1 / z0)) < 1e-8
        rest = np.sqrt(np.prod(prices(n, 0.5)))
        moving = np.sqrt(np.prod(prices(n, t)))
        assert abs(rest - 8 * n / (1 + n * n)) < 1e-13
        assert abs(moving / rest - np.sqrt(n * n + 1) / (2 * n)) < 1e-13

    n, d = s.symbols("n d", real=True, positive=True)
    r = (n**2 + 1) / 4
    m2 = r**2 / ((r + d**2) ** 2 - d**2)
    v = d / (r + d**2)
    assert s.simplify((m2 - 1 + (n**2 - 1) * v**2 / 2).diff(d, 2).subs(d, 0)) == 0
