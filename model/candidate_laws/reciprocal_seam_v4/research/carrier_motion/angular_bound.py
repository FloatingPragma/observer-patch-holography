"""An angular comparison without fixing speed, position or propagation distance."""

import json
from math import pi

import numpy as np
from flint import arb, ctx
from scipy.signal import fftconvolve

from . import seam_dimension
from .registration import HERE, digest

PAIR = (2, 6)
TAPER = 25
GRID = (160, 200, 252, 320)
LIMIT = 560
N = 320


def pulses():
    src = HERE / "angular_pulses.json"
    d = json.loads(src.read_bytes())
    assert (
        d["manifest_sha256"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    a = np.asarray(d["cumulative"]) / d["denominator"]
    assert a.shape == (210, len(d["indices"]), len(d["indices"]))
    assert np.max(abs(a - a.transpose(0, 2, 1))) < 1.1e-9
    assert all(d["areas"][i] == 1 and len(d["participants"][i]) == 6 for i in PAIR)
    return src, d, a


def sweep(u, scale):
    l, r = np.triu_indices(10, 1)
    k = np.arange(1, 211)
    p = np.arange(321) * 0.001
    f = np.einsum(
        "pn,nij->pij",
        2 / pi * np.sin(p[:, None] * k) * np.exp(-0.5 * (scale * 0.001 * k) ** 2),
        u,
    )
    g = fftconvolve(f, f, axes=0)[:321]
    diag = g.diagonal(axis1=1, axis2=2)
    assert np.min(diag[160:]) > 0
    V = g[160:, l, r] / np.sqrt(diag[160:, l] * diag[160:, r])
    ix = np.argmin(V, axis=0)
    lows = V.min(0)
    return {
        "sigma": scale * 0.001,
        "minimum_leg_eigenvalue": float(np.min(np.linalg.eigvalsh(f[1:]))),
        "below_minus_two_fifteenths": int(sum(lows < -2 / 15)),
        "below_minus_point_218": int(sum(lows < -0.218)),
        "links": [
            {
                "apertures": [int(a), int(b)],
                "minimum": float(c),
                "milli_phase": int(i + 160),
            }
            for a, b, c, i in zip(l, r, lows, ix, strict=True)
        ],
    }


def interval_read(d, ij, sigma):
    # Refuse to infer unseen lags. Enclose each supplied cumulative
    # reading to +/-1e-8, including rounding and relative replay error.
    a, b = ij
    pairs = [(a, a), (b, b), (a, b), (b, a)]
    x = [
        [arb(row[i][j]) / d["denominator"] + arb(0, "1e-8") for i, j in pairs]
        for row in d["cumulative"]
    ]
    g = [2 / arb.pi() * (-((sigma * (n + 1)) ** 2) / 2).exp() for n in range(210)]
    v = []
    for j in range(321):
        coeff = [w * (arb((n + 1) * j) / 1000).sin() for n, w in enumerate(g)]
        out = [
            sum(c * y for c, y in zip(coeff, z, strict=True))
            for z in zip(*x, strict=True)
        ]
        if j:
            assert out[0] > 0 and out[1] > 0
            for r in out[2:]:
                assert out[0] * out[1] > r**2
        v.append(out)
    rates = []
    for j in range(160, 321):
        m = [sum(v[t][q] * v[j - t][q] for t in range(1, j)) for q in range(4)]
        s = (m[0] * m[1]).sqrt()
        rates.append([m[2] / s, m[3] / s])
    return rates


def dim3(p, sigma, t):
    return (p * t).sinc() * (-((sigma * t) ** 2) / 2).exp()


def cyclic():
    # N angular nodes. The integrand is even under cosine reversal.
    # Strip bound for all t<=560 and p<=.320, sigma=.025.
    y = arb(1) / 2
    h = y.sinh()
    M = (98 * h**2 + arb("179.2") * h).exp() * (1 + arb("2.1875") * y.cosh())
    assert 2 * M / ((N * y).exp() - 1) < arb("1e-13")
    return [
        ((2 * arb.pi() * k / N).cos(), 1 if k in (0, N // 4) else 2)
        for k in range(N // 4 + 1)
    ]


def discriminate(scores, sigma, dim):
    # For the line and plane the tail can be bounded just at p=.160.
    # Split the arcsine integral at |x|=1/2. At a=sigma*T >= 14
    # use int exp(-z^2/2) dz=sqrt(pi/2) on z>=0, and integral
    # of z exp(-z^2/2) equal to 1.
    assert sigma == arb(1) / 40 or (sigma - arb(1) / 40).contains(0)
    assert (
        4 / (arb.pi() * arb(3).sqrt()) * ((arb.pi() / 2).sqrt() + arb(5) / 32) / 14
        + (1 + arb("2.1875")) * (-arb(49) / 2).exp()
    ) < arb(".075")
    error = arb(".05")
    assert scores[0][0] - error > arb(".075")
    nodes = cyclic() if dim == 2 else [(arb(1), 1)]
    stack = [(0, LIMIT)]
    count = 0
    while stack:
        a, b = stack.pop()
        count += 1
        t = arb((a + b) / 2)
        for j in GRID:
            p = arb(j) / 1000

            def val(q, p=p, t=t):
                z = t * q
                return (-((sigma * z) ** 2) / 2).exp() * (
                    (p * z).cos() - sigma**2 * z / p * (p * z).sin()
                )

            u = sum(n * val(q) for q, n in nodes) / (N // 2 if dim == 2 else 1)
            margin = (p + sigma**2 / p) * arb((b - a) / 2) + arb("1e-13") + error
            if all(abs(u - x) > margin for x in scores[j - 160]):
                break
        else:
            assert b - a > 1e-5, (a, b)
            c = (a + b) / 2
            stack.extend([(a, c), (c, b)])
    return count


def pair_bound(d):
    sig = arb(1) / 40
    r = interval_read(d, PAIR, sig)
    s = [discriminate(r, sig, i) for i in (1, 2)]
    T = arb("17.84")
    err = []
    for j, obs in enumerate(r, 160):
        y = dim3(arb(j) / 1000, sig, T)
        assert all(abs(y - v) < arb(".0446") for v in obs)
        err.extend([float(abs(y - v).upper()) for v in obs])
    assert all(v < arb("-.18247") for v in r[92])
    # Return an outer interval for every admissible 3D scale.
    # T > 80 is excluded by the sinc envelope at the first frequency.
    tol = arb(".045")
    assert r[0][0] - tol > arb(1) / (arb(".16") * 80)
    stack = [(0, 80)]
    keep = []
    while stack:
        a, b = stack.pop()
        t = arb((a + b) / 2)
        for j in GRID:
            p = arb(j) / 1000
            m = tol + (p + sig**2 / p) * arb((b - a) / 2)
            if all(abs(dim3(p, sig, t) - x) > m for x in r[j - 160]):
                break
        else:
            if b - a < 0.0001:
                keep.append((a, b))
            else:
                stack.extend([(a, (a + b) / 2), ((a + b) / 2, b)])
    return {
        "apertures": list(PAIR),
        "per_lag_tolerance": 1e-8,
        "sigma": 0.025,
        "anchors_milliradians": list(GRID),
        "intervals_by_direction": {
            str(j): [[float(x.lower()), float(x.upper())] for x in r[j - 160]]
            for j in GRID
        },
        "template_tolerance": 0.045,
        "ruled_out_line_and_plane_error": 0.05,
        "interval_boxes": s,
        "d_ge_4_error_lower": 0.18247 - 2 / 15,
        "example_counts": 17.84,
        "max_3d_error_upper": max(err),
        "admissible_3d_outer_counts": [
            min(a for a, b in keep),
            max(b for a, b in keep),
        ],
    }


def templates():
    # Same per-leg resolution as the ten-face experiment. A separate
    # planar *two*-leg control, with no normal translation or signed depth.
    from scipy.special import j0

    p = np.arange(321) * 0.001
    sig = 0.025
    q = np.arange(551) * 0.001
    g = np.exp(-0.5 * ((p[:, None] - q) / sig) ** 2) - np.exp(
        -0.5 * ((p[:, None] + q) / sig) ** 2
    )
    t = np.arange(4001) / 50
    f = g @ j0(q[:, None] * t)
    z = fftconvolve(f, f, axes=0)[160:321]
    return (
        t,
        z / z[:, :1],
        np.sinc(p[160:, None] * t / pi) * np.exp(-0.5 * (sig * t) ** 2),
    )


def confirmation(d, receiver, obs, seed):
    # Check both propagation directions against every allowed error.
    r = interval_read(d, (2, receiver), arb(1) / 40)
    eps = arb(".045")

    def ok(t):
        for k, v in enumerate(r, 160):
            y = dim3(arb(k) / 1000, arb(1) / 40, t)
            if not all(abs(y - x) < eps for x in v):
                return False
        return True

    if ok(arb(str(seed))):
        return True
    # The largest discrepancy from the proposed curve is tested first.
    # This only changes the search order.
    assert any(
        all(abs(x) - eps > arb(1000) / (k * 80) for x in v)
        for k, v in enumerate(r, 160)
    )
    stack = [(0, 80)]
    while stack:
        a, b = stack.pop()
        t = arb((a + b) / 2)
        p = np.arange(160, 321) / 1000
        delta = np.abs(
            obs - np.sinc(p * float(t) / np.pi) * np.exp(-0.5 * (0.025 * float(t)) ** 2)
        )
        for i in np.argsort(-delta):
            v = arb(int(i) + 160) / 1000
            y = dim3(v, arb(1) / 40, t)
            if all(
                abs(y - x) > eps + (v + arb(1) / 1600 / v) * arb((b - a) / 2)
                for x in r[i]
            ):
                break
        else:
            if ok(t):
                return True
            assert b - a > 1e-5
            c = (a + b) / 2
            stack.extend([(a, c), (c, b)])
    return False


def new_faces(d, u):
    # Scope was fixed after seeing the original ten and before opening
    # any receiver reached by crossing the reference face's boundary.
    extra = [j for j, a, n in d["across"] if a == 1 and n == 6 and j >= 10]
    assert d["indices"] == list(range(10)) + extra
    idx = np.arange(1, 211)
    p = np.arange(321) * 0.001
    v = np.einsum(
        "pn,nij->pij",
        2 / pi * np.sin(p[:, None] * idx) * np.exp(-0.5 * (0.025 * idx) ** 2),
        u,
    )
    target = fftconvolve(v, v, axes=0)[160:321]
    t, paired, sinc = templates()
    out = []
    for j in [6] + list(range(10, len(d["indices"]))):
        obs = target[:, 2, j] / np.sqrt(target[:, 2, 2] * target[:, j, j])

        def best(bank, obs=obs):
            errors = np.abs(bank - obs[:, None])
            mx = errors.max(0)
            h = int(np.argmin(mx))
            return {
                "time": float(t[h]),
                "max_error": float(mx[h]),
                "rms_at_that_time": float(np.sqrt(np.mean(errors[:, h] ** 2))),
            }

        s = best(sinc)
        c = best(paired)
        # Global obstruction uses the Lipschitz bound between grid points
        # and the sinc envelope beyond 80 counts. For affirmative trials,
        # a single witness suffices. These follow-up scores are numerical.
        lower = min(
            s["max_error"] - 0.01 * (0.32 + 0.025**2 / 0.16),
            float(np.max(abs(obs) - 1 / (80 * p[160:]))),
        )
        out.append(
            {
                "receiver": j,
                "at_centre": d["centres"][2],
                "at_receiver": d["participants"][j],
                "sinc": s,
                "grid_lower_with_tail": lower,
                "planar_pair": c,
                "most_negative": float(obs.min()),
                "d_ge_4_error_lower": max(0.0, float(-obs.min() - 2 / 15)),
                "angular_within_045": confirmation(d, j, obs, s["time"]),
            }
        )
    return out


def make():
    src, d, u = pulses()
    seam_dimension.certificate()
    with ctx.workprec(90):
        out = pair_bound(d)
        extra = new_faces(d, u)
    return {
        "source": {
            k: d[k] for k in ("manifest_sha256", "release", "run", "seed", "shot")
        },
        "input_sha256": digest(src),
        "scope": "2a to 2b. Finite registered circulation comparison. Ordered channels require the vacuum calibration. Isotropic angular templates with a common speed within a route, separate unknown scale in each dimension. Exploratory choice of aperture and filter.",
        "sweep": [sweep(u[:, :10, :10], t) for t in (25, 32, 40)],
        "bound": out,
        "additional": extra,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
