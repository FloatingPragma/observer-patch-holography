"""Independent regular-chart c2/c5 computation for two neutral collections."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import irfft2
from scipy.special import expit

HERE = Path(__file__).resolve().parent
U = np.array([[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]])
ORIGIN = np.zeros(2, dtype=int)
V = U + np.roll(U, -1, axis=0)  # three times owner position in face coordinates
B = np.array([[1.0, 0.0], [0.5, np.sqrt(3) / 2]])
C = 1 / np.sqrt(6)
K = np.sqrt(3) / 2 / (4 * np.pi * 18 * 1.5**1.5)


def grid(n):
    """c5 and static scalar kernels on a periodic regulator, zero mode removed."""
    w = np.pi * np.arange(n) / n
    k = w[: n // 2 + 1][None, :]
    lam = 4 * (np.sin(w[:, None]) ** 2 + np.sin(k) ** 2 + np.sin(w[:, None] - k) ** 2)
    lam[0, 0] = 1.0
    a = 1 / lam
    a[0, 0] = 0.0
    E = irfft2(a)
    G = irfft2(a / (36 * np.sqrt(lam * (1 - lam / 36))))
    return E - E[0, 0], G - G[0, 0]


def atom(z):
    """Three times owner position to the two honeycomb sublattices."""
    d = int(z[0] % 3)
    assert d in (1, 2) and z[1] % 3 == d
    return z // 3, d


def potential(E, x, y):
    """The owner Laplacian inverse (3I+adjacency)/lambda on neutral sums."""
    a, i = atom(x)
    b, j = atom(y)
    u, v = a - b
    if i == j:
        return 3 * E[u, v]
    h = i - j
    return E[u, v] + E[u + h, v] + E[u, v + h]


def detunings(E, centres, side, single=False, full=False):
    # At the source endpoints the mean charge is -1 each. At the probe
    # endpoints it is -3/2 each. Both clusters have exactly zero total charge.
    A = []
    P = []
    for j, u in enumerate(U):
        a, b = V[j - 1], V[j]
        c = V[(j + 1 if side == 1 else j - 2) % 6]
        A.append(([(a, -2), (b, 2)], [(a, -1), (b, -1), (c, 1), (3 * u - c, 1)]))
        h, k = V[j - 1], V[(j + (0 if single else 1)) % 6]
        P.append(
            (
                [(h, -1.5), (k, 1.5)],
                [(h, -1.5), (k, -1.5)] + [(V[i] + 9 * U[i], 1) for i in (0, 2, 4)],
            )
        )

    def couple(X, Y, r):
        return sum(a * b * potential(E, x, y + 3 * r) for x, a in X for y, b in Y) / 54

    def phases(da, a, dp, p, r):
        pair = [couple(da, p, r), couple(a, dp, r)]
        if not full:
            return pair
        i, j, c, d = [z for z, _ in a]
        other = [(i, 1), (j, 1), (c, -1), (d, -1)]
        return pair + [
            couple(da, dp, r),
            couple(other, dp, r),
            couple([(c, -2), (d, 2)], dp, r),
        ]

    return np.array(
        [[[phases(da, a, dp, p, r) for dp, p in P] for da, a in A] for r in centres]
    )


def propagate(G, centres, steps, single=False):
    """Differences of two dipoles of the triangular face step. Evolve the
    covariance and the causal pilot separately. Only the latter has a drive.
    """
    reach = steps + int(abs(centres).max()) + 4
    assert 2 * reach + 1 < G.shape[0]
    i = np.arange(-reach, reach + 1)
    D = G[np.ix_(i, i)]
    L = G[0, 0] * 2 - 2 * G[1, 0]
    F1 = np.exp(-16 * L / 2)
    # The third bond of the equilateral dual triangle has the same norm.
    F2 = np.exp(-9 * 3 * L / 2)

    def lap(a):
        s = a[1:-1, 1:-1]
        return (
            a[:-2, 1:-1]
            + a[2:, 1:-1]
            + a[1:-1, :-2]
            + a[1:-1, 2:]
            + a[2:, :-2]
            + a[:-2, 2:]
            - 6 * s
        ) / 9

    grid = np.vstack([ORIGIN, U])
    offset = centres[:, None, None, :] + grid[None, None, :, :] - grid[None, :, None, :]

    def read(a):
        z = offset + len(a) // 2
        f = a[z[..., 0], z[..., 1]]
        one = f[:, :1, :1] + f[:, 1:, 1:] - f[:, :1, 1:] - f[:, 1:, :1]
        return one if single else one + np.roll(one, -1, axis=2)

    past = D
    cur = D[1:-1, 1:-1] + lap(D) / 2
    old = np.zeros_like(past)
    Y = np.zeros_like(cur)
    out = [(read(D), read(old))]
    for n in range(1, steps + 1):
        out.append((read(cur), read(Y)))
        if n == steps:
            break
        new = 2 * cur[1:-1, 1:-1] - past[2:-2, 2:-2] + lap(cur)
        next_y = 2 * Y[1:-1, 1:-1] - old[2:-2, 2:-2] + lap(Y)
        next_y[len(next_y) // 2, len(next_y) // 2] -= n / 972
        past, cur = cur, new
        old, Y = Y, next_y
    return F1, F2, np.asarray(out).transpose(1, 0, 2, 3, 4)


def window(t):
    z = np.clip(t, 1e-10, 1 - 1e-10)
    return expit(1 / (1 - z) - 1 / z)


def grids(n):
    # Extrapolate before evolving, using separate finite-volume sequences
    # for the potential and for the covariance.
    i = np.arange(-n // 2, n // 2)
    a = tuple(v[np.ix_(i, i)] for v in grid(n))
    b = tuple(v[np.ix_(i, i)] for v in grid(2 * n))
    c = tuple(v[np.ix_(i, i)] for v in grid(4 * n))
    E = (4 * c[0] - b[0]) / 3
    G1 = 2 * b[1] - a[1]
    G2 = 2 * c[1] - b[1]
    G3 = (8 * G2 - G1) / 7
    return tuple(np.fft.ifftshift(z) for z in (E, G1, G2, G3))


def evaluate(base, positions, angles, F1, F2, D, Y, steps):
    """Work contrast from opposite source signs. Each contact sees the same window."""
    t = np.arange(steps + 1)
    w = window((steps - t) * C / (2 * base))
    x, y = 12 * D[: steps + 1], 12 * Y[: steps + 1]
    even = 0
    odd = 0
    signed = 0
    for ang in angles:
        a = 2 * (steps - t[:, None, None, None]) * ang[None, :, :, :, 0]
        b = 2 * steps * ang[None, :, :, :, 1]
        even += np.sinh(x) * np.cos(a) * np.cos(b) / 2
        odd += np.cosh(x) * np.sin(a) * np.sin(b) / 2
        # Sum all ordered source and probe sectors independently of the
        # reduced response. Each factor 1/8 includes the spectator lottery.
        for sigma in (-1, 1):
            for tau in (-1, 1):
                signed += (
                    np.exp(-sigma * tau * (x - 1j * y) - 1j * (sigma * a + tau * b)) / 8
                )
    kernel = F2 * (even + odd) * np.sin(y)
    np.testing.assert_allclose(kernel, -F2 * signed.imag, rtol=0, atol=1e-15)
    # The contrast of the high and low openings is -2, its gap F1.
    visibility = 2 * F1 * F2 * np.einsum("t,traj->rj", w, signed.imag) / 6
    # A two-hop coherence contributes twice at the common landing and
    # once with opposite sign at each alternative starting point.
    endpoints = (
        2 * visibility
        - np.roll(visibility, 1, axis=1)
        - np.roll(visibility, -1, axis=1)
    ) / 12
    acceleration = endpoints @ (V @ B / 3)
    expected = F2 * 144 * np.pi * K**2 / (128 * C)
    rows = []
    for i, (r, acc) in enumerate(zip(positions, acceleration)):
        pos = r @ B
        R = np.linalg.norm(pos)
        ax, ay = pos / R
        u = acc @ np.array([[-ax, -ay], [-ay, ax]]) / F1
        assert np.max(abs(Y[: int(R / 2) + 1, i])) == 0
        # Endpoint and sightline counts are derivatives of simulated probabilities.
        rows.append(
            dict(
                pos=r.tolist(),
                radius=R,
                through=visibility[i].tolist(),
                landing=endpoints[i].tolist(),
                inward_per_work=u[0],
                transverse_per_work=u[1],
                ratio=u[0] * R**2 / expected,
            )
        )
    return dict(steps=steps, rows=rows)


def measure(n, base):
    positions = np.array(
        [[k, 0] for k in range(base, 2 * base + 1, base // 4)]
        + [[3 * base // 4, 3 * base // 4], [base, base]]
    )
    steps = [int(np.ceil(end * base / C)) for end in (4.25, 5)]
    E, G1, G2, G = grids(n)
    angles = [detunings(E, positions, side) for side in [-1, 1]]
    F1, F2, (D, Y) = propagate(G, positions, max(steps))
    runs = [evaluate(base, positions, angles, F1, F2, D, Y, T) for T in steps]
    # The pilot depends only on the local chart. Recompute the covariance
    # with fewer modes, before the last finite-period extrapolation.
    f1, f2, (d, y) = propagate(G2, positions, steps[0])
    np.testing.assert_array_equal(y, Y[: len(y)])
    coarse = evaluate(base, positions, angles, f1, f2, d, y, steps[0])
    return dict(
        period=n,
        base=base,
        F1=F1,
        F2=F2,
        coefficient=F2 * 144 * np.pi * K**2 / (128 * C),
        other_period_ratios=[row["ratio"] for row in coarse["rows"]],
        runs=runs,
    )


def data():
    return [measure(n, base) for n, base in ((512, 16), (1024, 32))]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    arg = parser.parse_args()
    result = data()
    if arg.verify:
        old = json.loads((HERE / "readings.json").read_text())

        def check(x, y):
            if isinstance(x, dict):
                assert x.keys() == y.keys()
                for k, val in x.items():
                    check(val, y[k])
            elif isinstance(x, list):
                for u, v in zip(x, y, strict=True):
                    check(u, v)
            elif isinstance(x, float):
                np.testing.assert_allclose(x, y, atol=2e-13, rtol=2e-6)
            else:
                assert x == y

        check(result, old)
        print("Verified retarded acceleration, two windows and two mesh resolutions.")
    else:
        print(json.dumps(result, indent=2))
