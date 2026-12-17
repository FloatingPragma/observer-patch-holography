"""One guide clock, booked terminal turns, six held-out noncollinear ranges."""

import json
from math import comb, pi, sqrt

import numpy as np
from numpy.polynomial.chebyshev import chebval
from scipy.fft import dct
from scipy.special import roots_legendre

from . import compass_map as compass
from . import cut_carrier as c
from .registration import HERE, digest

AXES = HERE / "cut_axes_signs.json"
STOCK = HERE / "sky_orient_tapes.json"
ECHO = HERE / "cut_flight.json"
N = 64
EPS = 1e-12
MESH = (1, 5, 16, 32)


def tape_inputs():
    raw, prior = [json.loads(p.read_bytes()) for p in [AXES, c.PATH]]
    assert (
        digest(c.clock.MANIFEST) == raw["manifest_sha256"] == prior["manifest_sha256"]
    )
    assert digest(c.PATH) == raw["guide_signs_sha256"]
    h = raw["first_taps"]
    d = {k: (v - h["A"]) // 2 for k, v in h.items()}
    responses = {}
    for k, n in raw["stops"].items():
        x = prior["panels"]["A+"][str(d[k])][n][:2]
        y = prior["panels"]["A-"][str(d[k])][n][2:]
        responses[k] = 2 * np.array(x + y) - 1
    return raw, d, responses


def calibrate(raw, responses):
    # Only the E quadratures at C's first lobe set the angular pairing.
    u = responses["C"][:2]
    y = 2 * np.array(raw["rates"]["C"]) - 1
    t = y[:, :2] @ u / (u @ u)
    error = 4 * sqrt(2) * EPS / np.linalg.norm(u)
    links = len(raw["pairs"])
    table = t[: 144 * links].reshape(-1, 12, 12)
    loop = dict(zip(raw["loops"], t[144 * links :], strict=True))
    spare = {
        k: float(abs(2 * np.array(raw["rates"][k]) - 1 - np.outer(t, r)).max())
        for k, r in responses.items()
    }
    single = 2 * np.array(raw["single_frame"]["C"]) - 1
    return (
        table,
        loop,
        {
            "terminal_residuals": spare,
            "single_frame_error": abs(single - np.outer(t[:144], u)).max(),
            "trace_bound": error,
        },
    )


def character(t, j):
    # The real 3-level rotation has trace 1+2 cos theta.
    x = np.clip((3 * t - 1) / 2, -1, 1)
    a, b = np.ones_like(x), x
    y = a.copy()
    for _ in range(j):
        y += 2 * b
        a, b = b, 2 * x * b - a
    return y / (2 * j + 1)


def pairing(table, j):
    m = np.arange(-j, j + 1)
    if j > 5:
        # Resolve the three known harmonics before evaluating a character
        # at enough argument points. There are no extra pulse settings.
        base = pairing(table, 1)
        h = np.exp(-2j * pi * np.outer(np.arange(len(m)), [-1, 0, 1]) / len(m))
        table = (h @ base @ h.conj().T).real
    n = table.shape[-1]
    f = np.exp(2j * pi * np.outer(m, np.arange(n)) / n) / n
    z = f @ character(table, j) @ f.conj().T
    assert abs(z.imag).max() < 1e-11
    return z.real


def labels(j):
    return np.arange(-j, j + 1) / sqrt(j * (j + 1))


def dot_products(pairs, slots, weights):
    mu = labels((weights.shape[-1] - 1) // 2)
    gram = np.eye(len(slots))
    for (a, b), g in zip(pairs, 3 * mu @ weights @ mu, strict=True):
        i, j = slots.index(a), slots.index(b)
        gram[i, j] = gram[j, i] = g
    return gram


def orientation(slots, gram, loops):
    a, b = np.cos(pi / 12), np.sin(pi / 12)
    ans = {}
    for route, t in loops.items():
        if slots.index(route[0]) > slots.index(route[2]):
            continue
        idx = list(map(slots.index, route))
        block = gram[np.ix_(idx, idx)]
        # Signed determinant relative to the stated product order.
        common = a**3 - a * b * b * np.triu(block, 1).sum()
        back = loops[route[::-1]]
        det = 3 * (t - back) / (16 * common * b**3)
        ans[route] = {
            "trace": t,
            "reverse": back,
            "volume": det,
            "squared_prediction": np.linalg.det(block),
        }
    return ans


def tapes(d):
    responses = c.ordered(c.acquire())
    return {
        k: np.stack([responses["A+", a][0], responses["A-", a][1]])
        for k, a in d.items()
    }


def derivatives(signals):
    # Exact derivatives of the finite tapered Fourier transform in scaled
    # detuning, with normalization fixed separately on each pilot.
    n = c.LAGS
    root = np.array([1, 1j, -1, -1j])[n % 4]
    jet = np.array([(1j * n / N) ** r for r in range(3)]) * root * c.WINDOW / (2 * pi)
    x = {k: v @ jet.T for k, v in signals.items()}
    d = x["A"]
    ans = {}
    for k, v in x.items():
        z = v[:, 0] / d[:, 0]
        u = (v[:, 1] - z * d[:, 1]) / d[:, 0]
        w = (v[:, 2] - z * d[:, 2] - 2 * u * d[:, 1]) / d[:, 0]
        ans[k] = np.array([z, u, w])
    return x, ans


def split_jet(v, mu):
    s, t = (1 + mu) / 2, (1 - mu) / 2
    (a, b), (x, y), (q, r) = v
    return np.array(
        [
            a * b + 0 * mu,
            x * b * s + a * y * t,
            q * b * s * s + 2 * x * y * s * t + a * r * t * t,
        ]
    )


def curvature(x, w, y):
    a, b, f = x.conj()
    u, v, g = y
    return -3 * (f @ w @ u + 2 * b @ w @ v + a @ w @ g).real


def ranges(pairs, slots, table, signals):
    x, jet = derivatives(signals)
    mu = labels(1)
    arms = {a: split_jet(v, mu) for a, v in jet.items()}
    weights = pairing(table, 1)
    radii = {k: sqrt(curvature(arms["A"], np.eye(3) / 3, arms[k])) * N for k in slots}
    links = {
        a + b: sqrt(curvature(arms[a], w, arms[b])) * N
        for (a, b), w in zip(pairs, weights, strict=True)
    }
    g = np.eye(len(slots))
    for (a, b), t in links.items():
        r, s = radii[a], radii[b]
        i, j = slots.index(a), slots.index(b)
        g[i, j] = g[j, i] = (r * r + s * s - t * t) / (2 * r * s)
    return {
        "from_home": radii,
        "cross": links,
        "angle_gram": g.tolist(),
        "eigenvalues": np.linalg.eigvalsh(g).tolist(),
        "smallest_home_edge": abs(x["A"][:, 0]).min(),
        "derivative_max": np.max(
            abs(np.array(list(jet.values()))), axis=(0, 2)
        ).tolist(),
    }


def spectrum(signals, degree=128):
    # Chebyshev interpolation of the tap spectra on 0..12. It saves
    # replaying 1541 lags at every frequency split.
    p = 6 * (1 + np.cos(pi * (np.arange(degree) + 0.5) / degree))
    transform = np.exp(1j * (pi / 2 + p[:, None] / N) * c.LAGS) * c.WINDOW / (2 * pi)
    out = {}
    for k, x in signals.items():
        v = dct(x @ transform.T, type=2, axis=1) / degree
        v[:, 0] /= 2
        out[k] = v
    return out


def field(spec, p, mu):
    x = p[:, None] * (1 + mu) / 12 - 1
    lag = {}
    for a, z in spec.items():
        u = chebval(x, z[0])
        v = chebval(x[:, ::-1], z[1])
        assert max(abs(u).max(), abs(v).max()) < 0.5
        lag[a] = u * v
    local = lag["A"]
    assert local.real.min() > 0.09 and abs(local.imag).max() < 1e-10
    return {a: u / local for a, u in lag.items()}, pi * pi * local.real.mean(axis=1)


def profiles(pairs, table, spec, j, quad=120):
    p, w = roots_legendre(quad)
    p = 6 * (1 + p)
    mu = labels(j)
    f, local = field(spec, p, mu)
    w = 6 * w * p * np.exp(-p * p / 2) * sqrt(2 * pi) * local
    matrix = np.exp(-1j * np.outer(c.STOPS / N, p)) * w
    mix = pairing(table, j)

    def apply(a, b, pair):
        cov = np.sum((f[a].conj() @ pair) * f[b], axis=1)
        return -(matrix @ cov).imag

    measured = {a + b: apply(a, b, q) for (a, b), q in zip(pairs, mix, strict=True)}
    straight = {a + b: apply(a, b, np.eye(len(mu)) / len(mu)) for a, b in pairs}
    return (
        measured,
        straight,
        {
            "minimum_weight": mix.min(),
            "marginal_error": abs(mix.sum(axis=2) - 1 / len(mu)).max(),
            "amplitude_max": max(abs(v).max() for v in f.values()),
            "home_gain_max": abs(local).max(),
        },
    )


def reference(raw):
    # Only the held-out open-stock histogram and the four independent
    # active half echoes set the comparison predictions.
    tape = json.loads(STOCK.read_bytes())
    echoes = json.loads(ECHO.read_bytes())
    assert (
        raw["manifest_sha256"] == tape["manifest_sha256"] == echoes["manifest_sha256"]
    )
    slots = raw["slots"]
    assert list(slots.values()) == tape["probes"]
    calib = compass.stock(tape["stock"], list(slots.values())[:3])
    assert calib["rank"] == 3
    x = np.array(tape["stock"]) / compass.N
    h = np.eye(12) - 1 / 12
    _, axes = np.linalg.eigh(h @ (x + x.T) @ h / 2)
    v = axes[list(slots.values()), -3:]
    v /= np.linalg.norm(v, axis=1)[:, None]
    r = np.array([echoes["echoes"]["A" + k]["sweeps"] / 2 for k in slots])
    positions = dict(zip(slots, v * r[:, None], strict=True))
    lengths = {
        a + b: float(np.linalg.norm(positions[a] - positions[b]))
        for a, b in raw["pairs"]
    }
    dot_error = 2 * compass.GRAM / (1 - compass.GRAM)

    def uncertainty(a, b, distance):
        # First change the stock angle at measured radii. Then use
        # the norm triangle inequality on the two echo errors.
        ds = 2 * np.linalg.norm(positions[a]) * np.linalg.norm(positions[b]) * dot_error
        dt = sum(echoes["echoes"]["A" + k]["response_error"] / 2 for k in (a, b))
        return ds / (distance + sqrt(distance**2 - ds)) + dt

    return lengths, {
        "stock_cosines": (v @ v.T).tolist(),
        "half_echo": dict(zip(slots, r, strict=True)),
        "ranges": lengths,
        "range_error": max(uncertainty(a, b, d) for (a, b), d in lengths.items()),
    }


def resolution(signals, geom, dt):
    x, _ = derivatives(signals)
    lag_error = 4 * c.GAIN * EPS
    data = (
        lag_error
        * np.array([c.WINDOW @ abs(c.LAGS / N) ** r for r in range(3)])
        / (2 * pi)
    )
    home = abs(x["A"]).max(axis=0)
    z = np.array(geom["derivative_max"])
    dq = []
    # Differentiate numerator = home times normalized reply. Bound the
    # lower derivatives first and divide using the reduced denominator.
    for r in range(3):
        loss = data[r] + data[0] * z[r]
        for i in range(r):
            loss += comb(r, i) * (home[r - i] * dq[i] + data[r - i] * (z[i] + dq[i]))
        dq.append(loss / (geom["smallest_home_edge"] - data[0]))

    def mul(a, ea, b, eb):
        return a * eb + b * ea + ea * eb

    # Split fractions sum to one. The Leibniz coefficients on a single
    # arm thus form a convex combination at each derivative order.
    arm = [max(z[i] * z[r - i] for i in range(r + 1)) for r in range(3)]
    de = [
        max(mul(z[i], dq[i], z[r - i], dq[r - i]) for i in range(r + 1))
        for r in range(3)
    ]
    ds = 3 * sum(
        comb(2, i)
        * (mul(arm[i], de[i], arm[2 - i], de[2 - i]) + 3 * dt * arm[i] * arm[2 - i])
        for i in range(3)
    )
    nearest = min(geom["from_home"].values()) / N
    assert min(geom["cross"].values()) / N > nearest
    # At any grid node both pilots have modulus below .5. The home
    # product denominator is above .09 and amplitudes are at most 1.01.
    edge_error = mul(0.5, data[0], 0.5, data[0])
    response_error = 2.01 * edge_error / (0.09 - edge_error)
    w = (2 * 32 + 1) * 32 * 33 * dt / 2
    pair_error = mul(1.01, response_error, 1.01, response_error) + 1.01**2 * w
    return {
        "scaled_squared_range": ds,
        "range_sweeps": N * ds / (nearest + sqrt(nearest**2 - ds)),
        "spin32_pairing_one_norm": w,
        "spin32_absolute_profile": 2.51
        * mul(1.01**2, pair_error, 1.01, pi * pi * edge_error),
    }


def make():
    raw, d, responses = tape_inputs()
    slots = list(raw["slots"])
    pairs = raw["pairs"]
    t, loops, checks = calibrate(raw, responses)
    signals = tapes(d)
    g = dot_products(pairs, slots, pairing(t, 1))
    geom = ranges(pairs, slots, t, signals)
    s = spectrum(signals)
    scans = {j: profiles(pairs, t, s, j) for j in MESH}
    lengths, ref = reference(raw)
    predictions = {k: c.pulse(r / N, N) for k, r in lengths.items()}
    results = {}
    for j, (observed, straight, meta) in scans.items():
        compare = {k: c.record(v, predictions[k]) for k, v in observed.items()}
        results[j] = {
            **meta,
            "max_error": max(q["fractional_profile_error"] for q in compare.values()),
            "peaks": compare,
        }
    wrong = {
        k: c.record(v, predictions[k])["fractional_profile_error"]
        for k, v in scans[32][1].items()
    }
    return {
        **{
            k: raw[k]
            for k in (
                "manifest_sha256",
                "release",
                "run",
                "seed",
                "first_taps",
                "slots",
                "stops",
            )
        },
        "source_sha256": {p.name: digest(p) for p in [AXES, c.PATH, ECHO, STOCK]},
        "N": N,
        "sign_tolerance": EPS,
        "trace_checks": checks,
        "transition_gram": g.tolist(),
        "orientation": orientation(slots, g, loops),
        "edge": geom,
        "sign_error_bounds": resolution(signals, geom, checks["trace_bound"]),
        "independent": ref,
        "profile": results,
        "single_axis_control": wrong,
        "scope": "One guide clock at A. Booked local qutrit turns measure split correlations. Assignment of arms to slots, label selection, combining separate trials and character processing are supplied. The six cross readings are comparisons at A.",
    }


if __name__ == "__main__":
    print(json.dumps(c.clock.clean(make()), indent=2, allow_nan=False))
