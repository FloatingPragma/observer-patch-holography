"""Compare the v4 spectral shape and its derivative with a real differential measurement."""

from pathlib import Path
from math import pi
import json
import sys
import numpy as np
from scipy.linalg import toeplitz
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.reciprocal_seam_v4.research.carrier_motion import (  # noqa: E402
    guide_wien as g,
)

table = np.loadtxt(HERE / "dipole.csv", delimiter=",", skiprows=1)
labels, Y, dy = table[:, :3].T
source = json.loads((HERE / "firas.json").read_bytes())
Q = np.array(source["coefficients"])
assert g.digest(g.SOURCE) == source["sign_sha"]
H, K, C = 6.62607015e-34, 1.380649e-23, 299792458.0
nu = np.arange(5, 48) * 0.4538 * 100 * C
assert max(abs(labels - nu / (100 * C))) < 0.006
T = 2.725
DT = 0.003353 - 0.000003
BAND = H * nu / (K * T) <= 8
e, d = g.signs()
W = e * d
cov = toeplitz(Q) * np.outer(dy, dy)
assert np.linalg.eigvalsh(cov)[0] > 0


def continuum(v=nu, t=T, dt=DT):
    x = H * v / (K * t)
    return 2 * H * v**3 / C**2 * dt / t * x * np.exp(x) / np.expm1(x) ** 2 * 1e23


def local(v=nu, t=T, dt=DT, n=768, method="integral", split=0.5, rate=True, order=48):
    u, z, a = g.lines(W, n, method, order, split)

    def read(x):
        val = np.exp(-1j * x * u) * z
        return a + val.real.sum(), val.imag @ u

    b = np.log(read(-1)[0] / read(1)[0])
    x = H * v / (K * t * b)
    r, dr = np.array([read(a) for a in x]).T
    h = n + 0.5
    step = np.arctanh(1 / h) / pi if method != "uniform" else 1 / (pi * h)
    # At fixed clock unit the rate q(x) replaces x^2; the scale is unchanged under the boost.
    q = (2 * np.sin(step * x / 2) / step) ** 2 if rate else x**2
    dq = 2 * np.sin(step * x) / step if rate else 2 * x
    fac = 2 * H / C**2 * (b * K * t / H) ** 3 * 1e23
    spec = q * r
    return dict(
        temp=b,
        limit=float(max(x)),
        negative=int(sum(spec < 0)),
        monopole=fac * spec,
        dipole=fac * dt / t * (3 * spec - x * (dq * r + q * dr)),
    )


def modes(f):
    # Conditional Gaussian propagation. Monopole, velocity-scale and frequency errors act coherently.
    y = f()
    amp = y / DT * np.hypot(0.000024, 0.000006)
    thermal = (f(t=T + 0.001) - f(t=T - 0.001)) / 2
    frequency = (f(v=nu * 1.0003) - f(v=nu * 0.9997)) / 2
    M = np.column_stack([amp, thermal, frequency])
    return y, M


def main():
    sim, sa = modes(lambda **x: local(**x)["dipole"])
    ref, ra = modes(continuum)
    np.testing.assert_allclose(sim, table[:, 7], rtol=1e-8)
    np.testing.assert_allclose(ref, table[:, 4], rtol=1e-8)
    print("Peak", labels[sim.argmax()], sim.max(), ref.max(), Y.max())
    for mask in [BAND, np.ones(43, bool)]:

        def length(x, A):
            V = (cov + A @ A.T)[np.ix_(mask, mask)]
            return np.linalg.norm(np.linalg.solve(np.linalg.cholesky(V), x[mask]))

        z = length(sim - ref, sa)
        print(
            sum(mask),
            length(sim - Y, sa) ** 2,
            length(ref - Y, ra) ** 2,
            z,
            norm.cdf(z / 2),
        )
    assert local(method="uniform")["negative"] == 36


if __name__ == "__main__":
    main()
