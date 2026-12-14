"""Local readout including the vacuum term, and a failure beyond one contact."""

from math import pi
import numpy as np
from scipy.special import roots_hermitenorm

from . import sphere_field as s


def signals(out, t):
    # Physical flux has both a scale and a shear relative to canonical pbar.
    k = out["eigenvalues"]
    x, pbar = np.split(out["transform"][t], 2)
    unit = np.sqrt(s.KAPPA * out["area"][:, None]) * out["axes"]
    phi = unit @ (pbar + s.H * k[:, None] * x / 2)
    circulation = unit @ (k[:, None] * x)
    z = (11 * phi[[40, 41]] + 3 * circulation[[40, 41]]) / 18
    return z, phi


def second(out, t, arm):
    idx = s.ARMS.index(arm)
    m = out["mean"][t, idx]
    return out["cov_change"][t, idx] + np.outer(m, m)


def difference(out, t):
    return second(out, t, "mixed") - second(out, t, "parked")


def test_one_face():
    out = s.export()
    a = out["area"]
    c = out["curl"]
    j = out["active_index"]
    edge = c[j]
    assert tuple(out["seams"][j]) == (84, 87)
    assert np.flatnonzero(edge).tolist() == [40, 41]
    np.testing.assert_array_equal(edge[[40, 41]], [1, -1])
    assert max(abs(a[[40, 41]] - 1)) < 1e-12
    gamma = c.T @ (c @ (edge / a))
    np.testing.assert_allclose(gamma[[40, 41]], [7, -7], atol=1e-12, rtol=0)

    # Independent average over the single incident link, no truncated oscillators.
    k = out["eigenvalues"]
    nu = out["omega"]
    mu = out["background"][j]
    var = (out["active_sample"] ** 2) @ (s.KAPPA / (2 * nu))
    assert var + (mu + 1.5) ** 2 < 9
    x, b = roots_hermitenorm(64)
    w = np.hypot(pi / 4, (mu + x * np.sqrt(var) + 1.5) / 36)
    weights = b * (pi / (4 * w)) ** 2 / (4 * np.sqrt(2 * pi))
    f = np.sin(w) / w
    r = weights @ (f * (f - np.cos(w)))
    d = weights @ (f**2 - 1)
    assert abs(r - 0.04340765880304) < 1e-13
    assert abs(d + 0.04731586919135) < 1e-13

    z, phi = signals(out, 1)
    delta = difference(out, 1)
    np.testing.assert_allclose(
        phi @ delta @ phi.T, d * np.outer(edge, edge), atol=1e-11, rtol=0
    )
    # Supply the full canonical vacuum before computing each absolute rate.
    a0 = 11 / 18
    vac = (
        s.KAPPA
        * a[[40, 41]]
        * (
            out["axes"][[40, 41]] ** 2
            @ (a0**2 * nu / 2 + ((1 + a0) * s.H * k / 2) ** 2 / (2 * nu))
        )
    )
    np.testing.assert_allclose(
        vac, [18.45725188604, 18.52631304204], atol=1e-10, rtol=0
    )
    for arm, excess in (("mixed", r), ("parked", 0)):
        np.testing.assert_allclose(
            np.diag(z @ second(out, 1, arm) @ z.T) + vac,
            vac + 0.125 + excess,
            rtol=0,
            atol=1e-11,
        )
        np.testing.assert_allclose(
            z @ out["mean"][1, s.ARMS.index(arm)], [-0.25, 0.25], atol=1e-11, rtol=0
        )

    mixed, parked = [
        case["readings"]
        for case in s.receipt(out)
        if case["arm"] in ("mixed", "parked")
    ]
    assert abs(mixed[1]["displacement"] - parked[1]["displacement"]) < 1e-12
    assert abs(mixed[1]["excess"] - parked[1]["excess"] - r / 18) < 1e-11

    # One more visit on the same contact. The single-face estimate reverses sign.
    assert mixed[2]["excess"] - parked[2]["excess"] > 0.03287
    for record in (out, s.export(cap=8)):
        z, _ = signals(record, 2)
        estimate = np.diag(z @ difference(record, 2) @ z.T) / 18
        np.testing.assert_allclose(
            estimate, [-0.00154373745, -0.00151474492], rtol=0, atol=1e-10
        )
