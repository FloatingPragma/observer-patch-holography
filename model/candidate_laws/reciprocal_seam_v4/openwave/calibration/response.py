"""Calibrate a sweep observable with a one-marker reference on the same guide."""

from itertools import combinations

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...research.free_records.box import cli
from . import screen


def relative(sweep):
    """Anchor after the unique circular gap larger than pi."""
    mu, _ = screen.modes(sweep)
    a = -np.angle(mu)
    gaps = np.diff(np.r_[a, a[0] + 2 * np.pi])
    assert gaps.max() > np.pi
    ref = mu[(np.argmax(gaps) + 1) % len(mu)]
    lines = np.r_[0.0, np.sort(np.mod(-np.angle(mu[mu != ref] / ref), 2 * np.pi))]
    v = sweep / ref
    q = 2 * np.eye(3) - (1 - 1j) * v - (1 + 1j) * v.conj().T
    np.testing.assert_allclose(v.conj().T @ q @ v, q, atol=1e-13, rtol=0)
    return q, lines


def operator(u):
    a, b = screen.ops(np.array(u), RATE, 1 / PHASE_DENOMINATOR)
    return relative(b @ a)


def additive():
    """Try the same matrix acting on either lower, blocking occupied targets."""
    q, lines = operator((0, 1))
    s = Sector(((2, 5), (5, 21)), {2: 5, 5: 5, 21: 1}, (-2, -5))
    pairs = [{j for j, label in enumerate(w) if label == 5} for w in s.words]
    assert pairs == [{0, 1}, {0, 2}, {1, 2}]
    lift = np.zeros_like(q)
    for i, after in enumerate(pairs):
        for j, before in enumerate(pairs):
            if i == j:
                lift[i, i] = sum(q[k, k] for k in before)
            else:
                lift[i, j] = q[next(iter(after - before)), next(iter(before - after))]
    u = np.column_stack([s.evolve(2, e) for e in np.eye(3)])
    assert u[2, 0] == 0
    diff = (lift @ u - u @ lift)[2, 0]
    # In this three-holder example the two occupied sites also specify
    # one complementary site. Its two fields have the reversed sign.
    np.testing.assert_array_equal(s.fluxes, -(screen.Z + [0, 3])[::-1])
    a, b = screen.ops(np.array([0, 3]), RATE, 1 / PHASE_DENOMINATOR)
    np.testing.assert_allclose(u, (b @ a)[::-1, ::-1], atol=1e-13, rtol=0)
    complement, beats = operator((0, 3))
    corrected = complement[::-1, ::-1]
    np.testing.assert_allclose(corrected @ u, u @ corrected, atol=1e-13, rtol=0)
    readings = [meter(s.evolve(2 * m), corrected) for m in (0, 1, 2, 8, 32, 128)]
    assert np.ptp(readings) < 1e-11

    def f(t):
        return float(2 * (1 - np.cos(t) + np.sin(t)))

    return dict(
        exterior=list(s.exterior),
        fields=[list(f) for f in s.fluxes],
        complementary_lines=beats[1:].tolist(),
        complementary_readings=readings,
        independent_sum=sum(f(t) for t in lines[1:]),
        combined=f(sum(lines[1:])),
        sharp_change=float((u.conj().T @ lift @ u - lift)[0, 0].real),
        forbidden_amplitude=float(abs(u[2, 0])),
        commutator=[float(diff.real), float(diff.imag)],
    )


def meter(z, q):
    """Six real pair comparisons and three terminal address probabilities."""
    p = abs(z) ** 2
    total = p @ q.diagonal().real
    for i, j in combinations(range(3), 2):
        half = (p[i] + p[j]) / 2
        real = half - abs(z[i] - z[j]) ** 2 / 2
        imag = abs(z[i] - 1j * z[j]) ** 2 / 2 - half
        total += 2 * (q[i, j] * (real + 1j * imag)).real
    return float(total)


def compare(u):
    # Obtain the actual readings separately from the registered tree.
    sector = Sector(((2, 5), (5, 21)), {2: 5, 5: 1, 21: 1}, tuple(screen.Z[0] + u))
    np.testing.assert_array_equal(sector.fluxes, screen.Z + u)
    q, lines = operator(u)
    x, y, z = np.eye(3)
    r = (x - 1j * y) / np.sqrt(2)
    bare = operator((0, 0))[0]
    runs = {}
    for key, v in {
        "plus": (r + z) / np.sqrt(2),
        "minus": (r - z) / np.sqrt(2),
        "uniform": screen.START,
    }.items():
        data = []
        for m in (0, 1, 2, 8, 32, 128):
            end = sector.evolve(2 * m, v)
            data.append([m, meter(end, q), meter(end, bare)])
        assert np.ptp(np.array(data)[:, 1]) < 1e-11
        runs[key] = data
    return dict(
        offset=list(u),
        lines=lines[1:].tolist(),
        min_eigenvalue=float(np.linalg.eigvalsh(q)[0]),
        real=q.real.tolist(),
        imag=q.imag.tolist(),
        runs=runs,
    )


def read(mounted=False):
    info = screen.ports(mounted)
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        holders=list(screen.IDS),
        columns=["sweeps", "relative phase price", "unshifted meter"],
        trials=[
            compare(u) for u in [(0, 0), (0, 1), (1, 1), (-1, -1), (1, -1), (-1, 1)]
        ],
        additive=additive(),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
