"""Count resolvable signs from width-filtered scalar comparisons on a round cut.

Deterministic quadrature on the regular continuation. No archival counts.
"""

import json
from itertools import combinations, product
from math import log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre

from .registration import HERE, digest

PILOT = HERE / "plane_frame_source.json"
FLIGHT = HERE / "seam_ranges.json"
N = 24
M = 65536
EPS = 2e-8
BEAM = 13 / 8
PROGRAMMES = [(0.0, 1.0), (0.732, 1.0), (0.732, 0.8)]


def rule(n, lo, hi):
    x, w = roots_legendre(n)
    return (lo + hi + (hi - lo) * x) / 2, w * (hi - lo) / 2


def levels(beta):
    # The spatial coordinate of each filter is held throughout.
    # This changes its proper time versus coordinate time.
    return (1 - 2 * beta / 3) ** (1 / 3)


def folded(d2, width, order=52):
    # Negative derivative of C=(width^2+d^2)^(-1) wrt width^2.
    # Evaluate the integral over the smoothing settings on fixed links.
    t, w = rule(order, 0, pi / 2)
    y = np.cos(t) ** 2
    out = np.zeros_like(d2, dtype=float)
    for c, q in zip(y, w, strict=True):
        out += (4 / pi) * q * c / (1 + c * d2 / width**2) ** 2
    return out


def readings(beta, w, order=124):
    # Symbol via the scalar two-point comparisons in the original chart.
    # The receiver uses its own clock to select coordinate widths.
    x, v = rule(order, -1, 1)
    data = folded(2 * BEAM**2 * (1 - x), w / levels(beta))
    values = (v * data) @ legvander(x, N) / 2
    return values / values[0]


def signs(beta, w, n=22):
    # A direct angular measurement with no Legendre diagonal supplied.
    # Input corners are simultaneous superpositions of 3 mirror differences.
    z, weights = rule(n, -1, 1)
    angle = 2 * pi * np.arange(2 * n) / (2 * n)
    a, phi = np.meshgrid(z, angle, indexing="ij")
    a, phi = a.ravel(), phi.ravel()
    r = np.sqrt(1 - a * a)
    x, y = r * np.cos(phi), r * np.sin(phi)
    xyz = np.column_stack([x, y, a])
    f = np.column_stack([sqrt(3) * y, sqrt(15) * x * y, sqrt(15) * a * y])
    measure = np.repeat(weights / (4 * n), 2 * n)
    assert np.max(abs(f.T @ (f * measure[:, None]) - np.eye(3))) < 1e-11
    # The three input functions need only be tested at three mirror
    # differences. Take the centres on the receiver's positive side.
    where = np.array([[0, 1, 0], [0.6, 0.8, 0], [0, 0.8, 0.6]])
    wi = where[:, 1]
    mat = np.column_stack(
        [sqrt(3) * wi, sqrt(15) * where[:, 0] * wi, sqrt(15) * where[:, 2] * wi]
    )
    data = []
    for side in [1, -1]:
        dif = where * np.array([1, side, 1])
        d2 = BEAM**2 * ((dif[:, None, :] - xyz[None, :, :]) ** 2).sum(axis=2)
        data.append(folded(d2, w / levels(beta)) * measure)
    corners = np.array(list(product([-1, 1], repeat=3)))
    gain = np.mean((data[0] + data[1]).sum(axis=1) / 2)
    pairs = (data[0] - data[1]) @ (f @ corners.T) / (2 * gain)
    return corners, np.linalg.solve(mat, pairs).T


def count(gains, L=N, m=M):
    # Same ladder for all the independent sign writes.
    levels = gains[1 : L + 1]
    digits = np.ceil(levels * m - 0.5).astype(int)
    gap = np.min(0.5 / m - abs(levels - digits / m))
    return int(digits @ np.arange(1, L + 1)), gap


def decode(gains, L=N, m=M):
    n, gap = count(gains, L, m)
    if gap <= EPS:
        raise ValueError("uncertain active sign")
    r = gains[1] + EPS
    if r >= 1:
        raise ValueError("no finite tail")
    tail = r ** (L + 1) * (L + 1 - L * r) / (1 - r) ** 2
    radius = tail + L * (L + 1) / 2 * (1 / (2 * m) + EPS)
    return n, gap, radius


def meter(x):
    return complex(x[0], x[1])


def pilot():
    d = json.loads(PILOT.read_bytes())
    prior = json.loads((HERE / "plane_frame.json").read_bytes())
    assert prior["comparison_sha256"] == digest(PILOT)
    pairs = list(combinations(range(8), 2))
    out = {}
    for h in "LR":
        ref = d["local"][h]["pilots"]
        unit = meter(ref["zero"][0])
        lag = meter(ref["delayed"]) / unit
        # 1/lag=(1+i t/w)^2. All quantities in each local lag.
        width = 2 / (1 / lag).imag
        own = prior["recovered"][h]["one_local_lag"]
        assert own[0] <= width <= own[1]
        from_links = []
        for pair in [(5, 6), (5, 7), (6, 7)]:
            y = unit / meter(ref["links"][pairs.index(pair)]) - 1
            from_links.append(y.real)
        out[h] = {"width": width, "common_squared_distances": from_links}
    return out


def inspect(beta, w):
    gains = readings(beta, w)
    n, gap, bound = decode(gains)
    small, _ = count(gains, 2, 2)
    key, read = signs(beta, w)
    bad = int(np.sum(abs(read) > 0.25))
    expected = key * gains[[1, 2, 2]]
    assert np.max(abs(expected - read)) < 0.001
    Q = np.where(abs(read) > 0.25, np.sign(read), 0)
    assert (
        bad == 8 * small
        and len(np.unique(Q, axis=0)) == 2**small
        and np.max(abs(read)) < 0.75
    )
    # Independent radial and transverse surveys afterwards.
    u, d = rule(18, 0, 1)
    vol = 4 * pi * BEAM**3 * (d @ (u * u * (1 + beta * (1 - 5 * u * u / 3))))
    rim = BEAM * levels(beta)
    motion = 4 * pi * rim**2
    calibration = 4 * pi * w**2 * n / M
    assert abs(motion - calibration) <= 4 * pi * w**2 * bound
    return {
        "beta": beta,
        "width": w,
        "volume": vol,
        "survey_area": motion,
        "threshold_words": 2**small,
        "corner_comparisons": read.size,
        "corner_gap": float(np.max(abs(expected - read))),
        "allotments": n,
        "per_use_nats": n / M * log(2),
        "gain_gap": gap,
        "area_from_records": calibration,
        "area_allowance": 4 * pi * w**2 * bound,
        "dipole_quadrupole": gains[1:3].tolist(),
    }


def make():
    clocks = pilot()
    assert abs(clocks["L"]["width"] - clocks["R"]["width"]) < 1e-11
    rows = [inspect(beta, clocks["L"]["width"] * scale) for beta, scale in PROGRAMMES]
    reference = rows[0]
    diameter = 2 * sqrt(reference["area_from_records"] / (4 * pi))
    # Flight uses ordered scans, without the equal-time overlap formulas.
    h = json.loads(FLIGHT.read_bytes())
    assert digest(HERE / "seam_ranges_source.json") == h["input_sha256"]
    held = {}
    for i, j in ["LR", "RL"]:
        data = h["reports"][i]["points_before_sign"][j][0]
        assert all(
            abs(pi * r * r - reference["area_from_records"])
            < reference["area_allowance"]
            for r in data
        )
        held[i] = {"diameter": data, "predicted": diameter}
    return {
        "inputs": {p.name: digest(p) for p in (PILOT, FLIGHT)},
        "clocks": clocks,
        "degree": N,
        "bank": M,
        "normalized_error": EPS,
        "comparisons": rows,
        "reserved": held,
        "scope": "Deterministic regular scalar comparison. The radial conformal family and the comparison protocol are supplied.",
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
