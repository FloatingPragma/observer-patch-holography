"""Can the same reported current and radial loop readings obey a vacuum induction law?"""

import json

import numpy as np
from scipy.linalg import eigvalsh, null_space
from scipy.stats import chi2

from ..cycles import paths, prices
from ..rest import one
from . import ball, certificate, sources, volume

HERE = volume.HERE
ALPHA = 0.01 / 17
TRIAL = np.asarray(certificate.WITNESS)


def instruments(info, tape):
    M, N, C, signs, poly = ball.fan(info)
    mesh, _, _, a, b, x = paths.arrangements(info, tape["lab"])
    moved = (a != x) & ((a + b) % 2 == 1)
    tri = np.array(info["faces"])
    station = ball.chart(tri).xyz[tri].mean(axis=1)
    lo, hi = mesh.pair.T
    lengths = np.linalg.norm(station[lo] - station[hi], axis=1)
    spectrum = eigvalsh(C.T @ N @ C, M)
    rate = float(spectrum[-1])
    test = C @ TRIAL
    w = -signs * 2 / np.sum(abs(C), axis=0)
    y, z = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    np.testing.assert_allclose(-C * w, B.toarray(), atol=1e-12)
    return dict(
        volume=poly,
        lowest_electric=eigvalsh(N)[0],
        highest_mode=rate,
        trial=(test @ N @ test) / (TRIAL @ M @ TRIAL),
        stability_limit=2 / np.sqrt(rate),
        shortest_chord=lengths.min(),
        longest_moved=lengths[moved.any(axis=0)].max(),
        moved=int(moved.sum()),
    ), (M, N, C, w, z, y)


def coordinates(M, N, C, w, z, y):
    """Remove the common spoke mode and static electric reference. Leave gain free."""
    # h = signed, degree-weighted magnetic line-time readings.
    # Faraday: h[t+1]-h[t] + gain M^-1 C' N E[t] = 0, modulo common mode.
    n = len(z) - 1
    P = null_space(np.ones((1, n)))
    R = null_space(np.ones((1, len(w))))
    L = np.linalg.cholesky(prices.LOOP_VAR * (R.T * w**2) @ R)
    W = np.linalg.solve(L, R.T)
    A = W @ np.linalg.solve(M, C.T @ N)
    # The finite difference changes the covariance on adjacent labels.
    diff = np.diff(np.eye(n + 1), axis=0)
    tau, V = np.linalg.eigh(P.T @ diff @ diff.T @ P)
    gamma, U = np.linalg.eigh(3 * A @ A.T)
    if min(tau.min(), gamma.min()) <= 0:
        raise ValueError("missing contrast")
    time = (P @ V).T
    delta = time @ np.diff(z * w, axis=0) @ W.T @ U
    electric = time @ y[:-1] @ A.T @ U
    return delta, electric, tau[:, None], gamma[None, :]


def bounds(delta, electric, tau, gamma):
    """Enclose the accepted gains by bisection on [0,1] with g=x/(1−x)."""
    df = delta.size
    limit = chi2.isf(ALPHA, df)

    def pieces(x):
        value = (1 - x) * delta + x * electric
        return value, value**2 / ((1 - x) ** 2 * tau + x * x * gamma)

    def endpoint(q):
        stat = q.sum()
        return dict(chi2=stat, upper=chi2.sf(stat, df))

    left, right = pieces(0), pieces(1)

    def split(start, r, lo, hi, depth):
        # For each component the only interior minimum can be a zero.
        # Use the smaller squared endpoint, unless the signs differ.
        lower = np.where(lo[0] * hi[0] > 0, np.minimum(lo[1], hi[1]), 0).sum()
        if lower > limit + 1e-6:
            return []
        if not depth:
            return [(start, r)]
        mid = (start + r) / 2
        s = pieces(mid)
        return split(start, mid, lo, s, depth - 1) + split(mid, r, s, hi, depth - 1)

    cells = split(0.0, 1.0, left, right, 13)
    hull = None
    if cells:
        start, r = cells[0][0], cells[-1][1]
        hull = [start / (1 - start), None if r == 1 else r / (1 - r)]
    return dict(
        df=df,
        threshold=limit,
        zero=endpoint(left[1]),
        large=endpoint(right[1]),
        surviving_cells=len(cells),
        outer_gain=hull,
    )


def read(info, tape):
    geometry, data = instruments(info, tape)
    return dict(geometry=geometry, faraday=bounds(*coordinates(*data)))


def run():
    root = HERE / "fresh"
    if volume.records.booking.digest(root / "manifest.json") != sources.FRESH:
        raise ValueError("changed fresh records")
    cases = json.loads((root / "manifest.json").read_bytes())["cases"]
    out = {key: read(*volume.inbox(key, pin, root)) for key, pin in cases.items()}
    out[one.KEY] = read(*one.load(one.KEY, 0)[:2])
    return dict(alpha=ALPHA, cases=out)


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
