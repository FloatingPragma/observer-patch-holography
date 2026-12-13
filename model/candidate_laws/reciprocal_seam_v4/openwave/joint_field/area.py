"""Face derivatives of the fourth contact from four separate electric acquisitions."""

import numpy as np
from scipy.sparse import coo_matrix

from ...source import check_chart
from ...research.free_records.box import cli
from .vacuum import CHI, H, J, bank, compress, modes, oscillator
from .flight import STEPS, CAP, launch, step


def amplitudes(cap, steps=STEPS):
    wave, mean = bank(steps)
    f, _ = compress(wave, "joint")
    q, _ = np.linalg.qr(wave[:-1, :2].reshape(-1, 26).T)
    n, dest, src, mode, val = oscillator(q.shape[1], cap)
    raising = []
    for m in range(q.shape[1]):
        mask = mode == m
        raising.append(
            coo_matrix((val[mask], (dest[mask], src[mask])), shape=(n, n)).tocsr()
        )
    start = launch(n)

    def gram(v):
        # Include the top sector's missing raising term by normal ordering.
        v = v[:, :, :, 1].reshape(n, 6)
        down = np.stack([a.T @ v for a in raising], axis=2)
        up = np.stack([a @ v for a in raising], axis=2)
        w = np.concatenate((v[:, :, None], up, down), axis=2)
        g = np.array([z.conj().T @ z for z in w.transpose(1, 0, 2)])
        d = len(raising)
        g[:, 1 : d + 1, 1 : d + 1] = g[:, 0, 0, None, None] * np.eye(d) + g[
            :, 1 + d :, 1 + d :
        ].transpose(0, 2, 1)
        return g.reshape(3, 2, 1 + 2 * d, 1 + 2 * d)

    v = start
    for k in range(steps):
        v, _, _ = step(v, k, mean[k], f[k], cap)
    g = gram(v)
    launches = dict(
        strict=g.mean(axis=1), erased=g[:, 0], parked=gram(start).mean(axis=1)
    )
    if steps == 1:
        # Equal incoherent mixture of the two sharp launches. Parity is idle.
        sharp = start.copy()
        sharp[:, :, :, 1] = start[:, :, :, 0]
        other = sharp[:, [1, 0, 2]].copy()
        launches["mixed"] = (
            sum(gram(step(z, 0, mean[0], f[0], cap)[0])[:, 0] for z in (sharp, other))
            / 2
        )
    return q, launches


def reconstruct(lam, reports):
    # Each input matrix is a single-count second moment in the calibrated frame.
    d = 2 - lam
    a, b = d[:, None], d[None, :]
    s, t, u, v = reports[:4]
    p = s + a * b * t - u
    r = a * b * s + (a * a - 1) * (b * b - 1) * t - v
    delta = a * a - b * b
    mask = ~np.eye(len(lam), dtype=bool)
    x = np.diag(np.diag(p) / (2 * d))
    x[mask] = (p * b * (a * a - 1) - r * a)[mask] / delta[mask]

    def form(left, m):
        return (
            left[:, None] * left * s
            + m[:, None] * m * t
            + left[:, None] * m * x
            + m[:, None] * left * x.T
        )

    flux = form((lam - 1) / np.sqrt(lam), 1 / np.sqrt(lam))
    held = form(1 - d * d, d**3 - 2 * d)
    return flux, held


def compare(cap, steps=STEPS):
    q, launches = amplitudes(cap, steps)
    _, sites, c, area, k, axes, lift, rot, e = modes()
    basis = ((c / np.sqrt(area)) @ axes) / np.sqrt(k)
    lam = H * H * k
    assert min(np.diff(lam)) > 1e-6 and max(lam) < 1
    scaling = np.diag(basis.T @ lift)
    source = e @ basis
    prev = source
    current = (1 - lam) * source
    for _ in range(1, steps):
        prev, current = current, (2 - lam) * current - prev
    y = np.zeros((3, len(k)))
    y[1:] = J * basis[sites[:2]]
    base = current + y
    nxt = (2 - lam) * current - prev + (1 - lam) * y
    coasts = [base, nxt]
    for _ in range(3):
        coasts.append((2 - lam) * coasts[-1] - coasts[-2])
    # In the parked or moving charge sector J is added to E, with Phi fixed.
    terminal = (current - prev) / np.sqrt(lam)
    phi = np.sqrt(area)[:, None] * axes
    # Quadrature-square norms on both the exact and the projected unit vectors.
    radius = 0.545
    weighted = np.exp(radius**2) * np.sqrt(radius**4 + 5 * radius**2 + 4)

    def envelope(m, s):
        return (
            m * m
            + 2 * abs(m) * s * (radius + np.sqrt(1 + radius**2))
            + 4 * s * s * weighted
        )

    assert sum(envelope(terminal, scaling)) < (7800 if steps == STEPS else 8500)
    assert max(envelope(phi @ terminal, np.sqrt((phi**2) @ (scaling**2)))) < (
        980 if steps == STEPS else 1500
    )
    d = 2 - lam
    gain = CHI * sum(
        (
            abs((lam - 1) ** 2 + (lam - 1) / d)
            + abs(1 + (lam - 1) * d)
            + abs((1 - lam) / d)
        )
        / lam
    )
    assert gain < 0.493
    result = {}
    for label, g in launches.items():

        def excess(means, factors):
            # Sum unnormalized branches. Remove c5 covariance and the held-10 mean square.
            f = factors[:, None] * q.conj()
            vacuum = (f.conj() @ f.T).real
            reading = np.zeros_like(vacuum)
            for mu, z in zip(means, g, strict=True):
                v = np.column_stack((mu, f, f.conj()))
                reading += (v.conj() @ z @ v.T).real
            return reading - vacuum - np.outer(means[0], means[0])

        flux_means = np.tile(terminal, (3, 1))
        readings = coasts
        if label == "parked":
            # Holding the lower freezes its location only. Each static branch
            # drives the free field from the very first count.
            old = source + y
            new = (1 - lam) * old
            for _ in range(1, steps):
                old, new = new, (2 - lam) * new - old
            flux_means = (new - old) / np.sqrt(lam)
            readings = [new, (2 - lam) * new - old]
            for _ in range(3):
                readings.append((2 - lam) * readings[-1] - readings[-2])
        reports = [
            excess(x, scaling * rot ** (steps + t)) for t, x in enumerate(readings)
        ]
        z, held = reconstruct(lam, reports)
        direct = excess(
            flux_means,
            scaling * (rot**steps - rot ** (steps - 1)) / np.sqrt(lam),
        )
        np.testing.assert_allclose(z, direct, rtol=0, atol=3e-10)
        np.testing.assert_allclose(held, reports[4], rtol=0, atol=3e-10)
        # Fix each basis sign by its largest absolute seam component.
        signs = np.sign(basis[np.argmax(abs(basis), axis=0), np.arange(len(lam))])
        rows = [
            (t * np.outer(signs, signs))[np.tril_indices(len(t))].tolist()
            for t in reports
        ]
        sensitivity = CHI * np.diag(phi @ z @ phi.T)
        total = float(np.sum(sensitivity / area))
        assert abs(total - CHI * np.trace(direct)) < 1e-11
        result[label] = dict(
            electric_lower_triangles=rows,
            derivative=sensitivity.tolist(),
            uniform=total,
            electric_excess=[float(t.trace()) for t in reports],
        )
    return result


def three_only():
    # Positive symmetric added noise in the two lowest modes. The two
    # calibrations share counts 0..2. Cross-correlation changes the pressure.
    _, _, _, area, k, axes, _, _, _ = modes()
    lam = H * H * k[:2]
    d = 2 - lam
    x = np.array([[0.0, d[0]], [-d[1], 0.0]]) / 4
    joint = np.block([[np.eye(2), x], [x.T, np.eye(2)]])
    assert min(np.linalg.eigvalsh(joint)) > 0
    u = np.eye(4)[:2]
    v = np.eye(4)[2:]
    for _ in range(3):
        np.testing.assert_allclose(u @ joint @ u.T, u @ u.T, atol=1e-14, rtol=0)
        u, v = v, d[:, None] * v - u
    delta = u @ (joint - np.eye(4)) @ u.T
    wave = np.hstack([np.diag((lam - 1) / np.sqrt(lam)), np.diag(1 / np.sqrt(lam))])
    row = np.sqrt(area[0]) * axes[0, :2] @ wave
    change = CHI * abs(row @ (joint - np.eye(4)) @ row)
    assert change > 1e-6 and abs(delta[0, 1]) > 1e-5
    return dict(fourth_cross_gap=float(abs(delta[0, 1])), face_zero_gap=float(change))


def read(mounted=False):
    source = check_chart(mounted)
    fine = compare(CAP)
    coarse = compare(6)
    for key in fine:
        np.testing.assert_allclose(
            fine[key]["derivative"], coarse[key]["derivative"], rtol=0, atol=1e-8
        )
    return dict(
        manifest=source["manifest_sha256"],
        caps=[6, CAP],
        count=STEPS,
        three_only=three_only(),
        readings=fine,
    )


if __name__ == "__main__":
    cli(read, __file__)
