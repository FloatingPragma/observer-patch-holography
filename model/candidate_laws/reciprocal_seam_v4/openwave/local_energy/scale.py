"""Can field and charged timing readings calibrate one complete-source comparison?"""

from collections import defaultdict
from math import atan2, hypot, pi, sin, cos, sqrt

import numpy as np

from ...source import check_chart
from ...research.common_source import price
from ...research.contact_price import release
from ...research.free_records.box import cli
from ...research.scale import test_scale as visitor
from ...research.tie_code import study
from ..joint_field import first, vacuum

R = (0, 3)
ETA = 1 / 4
ERR = 1e-6


def field():
    c, _, w, area, _, _, lift, _, _ = vacuum.modes()
    k = first.bank(c)
    r = c.index[R]

    # A calibrated phase exp(-i eta E_R) changes flux by -kappa eta C_R.
    def response(eta):
        b = -vacuum.KAPPA * eta * w[r] / area
        e = vacuum.H * (w @ b)
        return e

    y = (response(-ETA) - response(ETA)) / 2
    t = ETA * k[r, r] / 2
    chi = t / y[r]
    assert 0 < t and y[r] > ERR
    np.testing.assert_allclose(y, ETA * k[:, r] / (2 * chi), atol=1e-12, rtol=0)
    # Check all c5 spectral variances independently in the measured electric axes.
    lam, frame = np.linalg.eigh(k)
    lam, frame = lam[-26:], frame[:, -26:]
    theta = np.arccos(1 - lam / 2)
    normal = frame.T @ lift
    covariance = normal @ normal.T
    var = np.sqrt(lam / (1 - lam / 4)) / (4 * chi)
    np.testing.assert_allclose(covariance, np.diag(var), atol=2e-11, rtol=0)
    # Single-quantum excess Q from the three electric acquisitions.
    gap = 2 * chi * np.diag(covariance) * (4 - (2 - lam) ** 2) / (2 * lam)
    np.testing.assert_allclose(gap, np.sin(theta), atol=1e-12, rtol=0)
    return dict(
        k_rr=float(k[r, r]),
        signed_half_difference=float(y[r]),
        eta=ETA,
        chi=float(chi),
        chi_interval=[float(t / (y[r] + ERR)), float(t / (y[r] - ERR))],
        lines=np.column_stack((theta, np.diag(covariance), gap, theta / gap)).tolist(),
    )


def meter(data):
    p, o = price.pulse(0, 1, 0)
    chi = data["chi"]
    s = 1 - 2 * o
    assert s > 2 * ERR
    g = chi * p / s
    lo, hi = data["chi_interval"]
    bounds = [lo * (p - ERR) / (s + 2 * ERR), hi * (p + ERR) / (s - 2 * ERR)]
    w = hypot(g, chi / 2)
    alias = 1 + pi / w
    assert abs((g * sin(w) / w) ** 2 - p) < 1e-12
    return dict(
        transfer=p,
        odd=o,
        g=g,
        g_interval=bounds,
        alias_factor=alias,
        alias_response=data["signed_half_difference"] / alias,
    )


def line(chi, g):
    # The two visitor settings have detuning of opposite sign but the same w.
    w = hypot(g, 1.5 * chi)
    return [2 * w, 2 * abs(sin(w))]


def reflected(word):
    return tuple(9 - x if x in (4, 5) else x for x in word)


def arm(p, chi, g, layer, omit_return=False):
    # Keep the charge pattern. Colour-colour exchanges cancel in the overlap.
    x = {w + (4 + p,): a / sqrt(162) for w, a in study.patterns(p).items()}

    def cut(w):
        links = study.prefix(w)[1:-1]
        assert links[-1] == 3 * p
        return links[:-1] if omit_return else links

    x = {w: a * np.exp(-1j * chi * sum(e * e for e in cut(w))) for w, a in x.items()}
    for k in layer:
        out = defaultdict(complex)
        for w, a in x.items():
            v = w[:k] + w[k : k + 2][::-1] + w[k + 2 :]
            d = chi * (cut(v)[k] ** 2 - cut(w)[k] ** 2) / 2
            t = hypot(g, d)
            z = a * np.exp(-1j * (g + d))
            out[w] += z * (cos(t) + 1j * d * sin(t) / t)
            out[v] += z * 1j * g * sin(t) / t
        x = out
    assert abs(sum(abs(z) ** 2 for z in x.values()) - 1) < 1e-12
    return x


def echo(chi, g, layer, omit_return=False):
    assert layer == [6, 2]
    n, p = [arm(i, chi, g, layer, omit_return) for i in (0, 1)]
    z = sum(a.conjugate() * p[reflected(w)] for w, a in n.items())
    return [float(z.real), float(z.imag)]


def direct(layer):
    # Retain all six colour identities and both companions. Measure the
    # reflection sign on two different coherent settings of the source.
    w, stride, codes, cuts, _, launch = release.setup()
    partner = np.searchsorted(codes, np.where(w >= 4, 9 - w, w) @ stride)
    np.testing.assert_array_equal(launch[partner, 0], launch[:, 1])
    v = launch @ np.array([[1, 1], [1, -1j]]) / sqrt(2)
    v *= np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    for k in layer:
        a, b, swap = release.block(k, release.RATE, w, stride, codes, cuts)
        v = a * v + (b * v)[swap]
    return ((abs(v + v[partner]) ** 2).sum(axis=0) / 2 - 1).tolist()


def read(mounted=False):
    meta = check_chart(mounted)
    layout, _ = study.source(mounted)
    seats, _, layers = release.paths(mounted)
    layer = layers[0]
    assert layer == [6, 2]
    f = field()
    m = meter(f)
    chi, g = f["chi"], m["g"]
    scale = m["alias_factor"]
    trial = visitor.run(mounted)
    predicted = line(chi, g)
    observed = [float(trial["angle"]), float(trial["half"])]
    np.testing.assert_allclose(predicted, observed, rtol=0, atol=1e-12)
    intervals = np.array(
        [line(a, b) for a, b in zip(f["chi_interval"], m["g_interval"], strict=True)]
    )
    assert 0 < intervals[0, 0] < intervals[1, 0] < pi
    assert 1.4 < intervals[0, 1] < intervals[1, 1] < 1.44
    estimate = echo(chi, g, layer)
    internal = echo(chi, g, layer, True)
    assert abs(complex(*estimate) * np.exp(9j * chi) - complex(*internal)) < 1e-12
    actual = direct(layer)
    np.testing.assert_allclose(actual, estimate, rtol=0, atol=1e-12)
    dc = max(abs(x - chi) for x in f["chi_interval"])
    dg = max(abs(x - g) for x in m["g_interval"])
    # Nine cuts, absolute flux at most six, two involutions, two arms.
    bound = 2 * (9 * 36 * dc + 4 * dg)
    return dict(
        level1=meta["manifest_sha256"],
        level3=visitor.pilot.HASH,
        level202=layout["manifest_sha256"],
        input_error=ERR,
        field=f,
        bridge=m,
        visitor=dict(
            predicted=predicted,
            observed=observed,
            bounds=intervals.tolist(),
            aliased_phase=line(chi * scale, g * scale),
        ),
        complete=dict(
            holders=seats,
            matching=layer,
            predicted=estimate,
            observed=actual,
            phase=atan2(estimate[1], estimate[0]),
            visibility=hypot(*estimate),
            without_return=internal,
            internal_phase=atan2(internal[1], internal[0]),
            error=bound,
            alias=echo(chi * scale, g * scale, layer),
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
