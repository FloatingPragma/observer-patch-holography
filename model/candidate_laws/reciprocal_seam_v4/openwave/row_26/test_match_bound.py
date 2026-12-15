"""Two local match questions, one area candidate and its finite range of validity."""

import numpy as np
from flint import arb, ctx
from . import survey_kernel as s, past_price as r


def info(x):
    return x * np.log(3 * x) + (1 - x) * np.log(1.5 * (1 - x))


def derivative(x):
    return np.log(2 * x / (1 - x))


def test_reference_and_constants():
    with ctx.workprec(160):
        beta = s.calibration()[2]
        labels = (
            [arb(0)] * 10
            + [(3 - arb(3).sqrt()) / 2] * 8
            + [(3 + arb(3).sqrt()) / 2] * 8
            + [arb(3)]
        )
        z = sum((-beta * q).exp() for q in labels)
        p = [(-beta * q).exp() / z for q in labels]
        mean = sum(a * b for a, b in zip(p, labels, strict=True))
        var = sum(a * (b - mean) ** 2 for a, b in zip(p, labels, strict=True))
        assert arb(".24788") < mean < arb(".24789") and var < arb(".242")
        u = (3 - mean) / 6
        g = 6 * beta / (2 * u / (1 - u)).log()
        assert arb("13.74942") < g < arb("13.74943")
        margin = 1 / (2 * arb(".495")) - 2 * g / 35
        assert margin > arb(".224")
        assert 1 / (2 * arb(".495")) < arb("1.011")
        excess = -3 * beta - z.log() - g * (1 - u).log()
        assert arb("2.15888") < excess < arb("2.15889")


def test_two_settings_and_timing_controls():
    e = s.m.e
    eye = np.eye(27)
    swaps = [eye.reshape((3,) * 6).swapaxes(j, j + 1).reshape(27, 27) for j in range(2)]
    # Direct summation of the local letter tests in four bases.
    bases = [np.eye(3)]
    d = np.arange(3)
    for k in range(3):
        bases.append(
            np.exp(2j * np.pi * (k * d[:, None] ** 2 + d[:, None] * d) / 3) / np.sqrt(3)
        )

    def same(j):
        result = np.zeros_like(eye, dtype=complex)
        for f in bases:
            for v in f.T:
                a = np.outer(v, v.conj())
                c = [np.eye(3)] * 3
                c[j] = c[j + 1] = a
                result += np.kron(np.kron(c[0], c[1]), c[2]) / 4
        return result

    for j, cut in enumerate(("A", "B")):
        T = (eye + 1j * swaps[j]) / (1 + 1j)
        now = same(j)
        lag = T.conj().T @ same(1 - j) @ T
        q = e.ordered(cut)
        np.testing.assert_allclose(3 * eye - 2 * now - 4 * lag, q, rtol=0, atol=2e-14)
        # A common weight for conditional information cannot work on both cuts.
        for rho in e.triples(s.full_reference(cut)):
            c, v = [float(np.trace(rho @ h).real) for h in [now, lag]]
            a = derivative(v) / (2 * derivative(c) + derivative(v))
            assert abs(a - [0.342190, 0.401368][j]) < 1e-6
            assert abs((c + 2 * v) / 3 - 0.45868584548) < 1e-10
        # The hit effects differ even at a fixed score. With a prescribed
        # orientation for the active comparison, q and P are independent.
        assert np.linalg.matrix_rank(np.stack([eye, q, now]).reshape(3, -1)) == 3


def test_withheld_comparisons():
    e = s.m.e
    beta = float(s.calibration()[2])
    values = np.repeat(e.VALUES, e.RANKS)
    p0 = np.exp(-beta * values)
    p0 /= p0.sum()
    initial = (3 - p0 @ values) / 6
    g = 6 * beta / derivative(initial)
    for t, x in r.stops():
        if t not in (1, 2):
            continue
        cut = "BA"[t % 2]
        u = e.labels(cut)
        for j, a in enumerate(e.triples(r.marginal(x, [1, 2, 3, 4]))):
            change = (u.conj().T @ a @ u).diagonal().real / (33 * 729)
            for sign in [1, -1]:
                p = p0 + sign * change / 400
                delta = (p - p0) @ values
                dr = -delta / 6
                assert abs(abs(dr) - 1 / 59400) < 1e-14
                assert np.sign(delta) == sign * (-1) ** (j + t)
                energy = e.entropy(p) - e.entropy(p0)
                combined = energy + g * (info(initial + dr) - info(initial))
                assert combined < -0.2 * delta**2
                # Independently, each of eight mixed labels in each band
                # changes by the same signed amount from D/297.
                shift = np.sqrt(3) * np.sign(delta) / (2 * 297 * 400)
                x, y = p0[[10, 18]]
                bulk = 8 * (
                    (x - shift) * np.log1p(-shift / x)
                    + (y + shift) * np.log1p(shift / y)
                )
                z = initial + dr
                edge = z * np.log1p(dr / initial) + (1 - z) * np.log1p(
                    -dr / (1 - initial)
                )
                assert abs(combined + bulk - g * edge) < 1e-14
                assert -5.141e-8 < combined < -5.133e-8
    # Measuring at equal times instead misses the response.
    # Dropping the pooled sign by changing to the wrong time gives zero
    # first variation in that reading while the interior slope is nonzero.
    assert beta * 4 / 99 > 0.04884
