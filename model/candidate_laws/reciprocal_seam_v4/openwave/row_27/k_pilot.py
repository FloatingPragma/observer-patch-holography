"""A fixed test of positive scalar transfer on K's three reciprocal pulses."""

from hashlib import sha256
import json
from math import cosh, exp, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.special import ive

from . import eleven_faces as faces

RAW = Path(__file__).with_name("k_lags.json")
OUT = Path(__file__).with_suffix(".json")
SCALE = 10**11
TRI = np.triu_indices(3)
N = np.arange(1, 201)
ERROR = 1e-8 + 1 / SCALE
CENTRES = np.arange(27, 60, 4)
V = np.array([10, -140, 403, -368, -207, 631, -148, -390, 258])
AREA = np.array([1, 2, 1])


def extract(root):
    """Re-read the two original transfers, including both orientations."""
    meta = json.loads(faces.OUT.read_text())
    if faces.digest(root / "acquisition.json") != meta["acquisition_sha256"]:
        raise ValueError("wrong acquisition")
    ids = meta["faces"]["K"]
    runs = []
    for file in ("small.npy", "large.npy"):
        if faces.digest(root / file) != faces.SIGNAL:
            raise ValueError(file)
        u = np.load(root / file, allow_pickle=False)[:, ids][:, :, ids]
        assert u.shape == (210, 3, 3)
        v = np.rint(SCALE * u[:, TRI[0], TRI[1]]).astype(np.int64)
        assert np.max(abs(v / SCALE - u[:, TRI[1], TRI[0]])) < 1 / SCALE
        runs.append(v.T.tolist())
    assert runs[0] == runs[1]
    return dict(
        runs=faces.RUNS,
        source=faces.SIGNAL,
        home=meta["homes"]["K"],
        faces=ids,
        scale=SCALE,
        upper_triangle=runs[0],
    )


def records():
    raw = json.loads(RAW.read_text())
    meta = json.loads(faces.OUT.read_text())
    assert raw["runs"] == faces.RUNS and raw["source"] == faces.SIGNAL
    assert raw["home"] == meta["homes"]["K"] == 1597177787
    assert raw["faces"] == meta["faces"]["K"] == [7, 12, 3]
    assert np.array_equal(np.array(meta["areas"])[raw["faces"]], AREA)
    assert raw["scale"] == SCALE
    q = np.zeros((211, 3, 3))
    q[1:, TRI[0], TRI[1]] = q[1:, TRI[1], TRI[0]] = (
        np.array(raw["upper_triangle"]).T / SCALE
    )
    base = np.array(meta["first_four"])[:, raw["faces"]][:, :, raw["faces"]]
    assert np.max(abs(q[1:5] - base)) < 1 / SCALE
    return q


def shifted(q, d):
    """Matched filtering on the odd sine sequence. Free record one is U0."""
    if not 0 <= d <= 10:
        raise ValueError("at most ten intervals")
    return (q[N + d] + np.sign(N - d)[:, None, None] * q[abs(N - d)]) / 2


def heat_weights(t, native=False):
    if native:
        return 2 * N * ive(N, 2 * t)
    return N * np.exp(-N * N / (4 * t)) / sqrt(pi * t)


def tail(t, native):
    # Norm of shifted U_{n-1} is at most n. For I_n use the exponential
    # generating function with argument exp(1) and discard all other terms.
    n = len(N) + 1
    if native:
        first = 2 * n * n * exp(-n + 2 * t * (cosh(1) - 1))
        ratio = ((n + 1) / n) ** 2 / exp(1)
    else:
        first = n * n * exp(-n * n / (4 * t)) / sqrt(pi * t)
        ratio = ((n + 1) / n) ** 2 * exp(-(2 * n + 1) / (4 * t))
    assert ratio < 1
    return first / (1 - ratio)


def third(q, native=False):
    w = np.zeros(len(N))
    omitted = 0
    for j, c in enumerate([1, -3, 3, -1], start=2):
        t = 196 / j
        w += c * heat_weights(t, native)
        omitted += abs(c) * tail(t, native)
    err = ERROR * abs(w).sum() + omitted + 1e-10
    v = np.stack([np.einsum("n,nij->ij", w, shifted(q, d)) for d in range(11)])
    upper = ((v + err) / np.outer(AREA, AREA)).max(axis=(1, 2))
    assert np.all(upper[:10] < (33 * np.arange(10) ** 2 - 1460) * 1e-6)
    # Equal copies of slot 0 separated by ten writes.
    control = (v[0, 0, 0] + v[10, 0, 0]) / 2
    assert control - err > 5e-5
    return dict(
        upper_ppm=np.ceil(1e6 * upper).astype(int).tolist(),
        error_below_1e_minus_10=int(np.ceil(1e10 * err)),
        pair_ten_ppm=int(round(1e6 * control)),
    )


def pulse_weights():
    """Collapse all 81 Gaussian comparisons before bounding input error."""
    x = CENTRES
    g = x[:, None] + x
    coeff = (
        (100 * np.outer(V, V) / (V @ V)) * np.exp(-((x[:, None] - x) ** 2) / 144) / g
    )
    m = g.reshape(-1, 1)
    odd = (np.exp(-((m - N) ** 2) / 144) - np.exp(-((m + N) ** 2) / 144)) / sqrt(
        144 * pi
    )
    # Worst tail starts beyond centre 118, using |u_n| <= n.
    n = len(N) + 1
    rem = n * exp(-((n - g.max()) ** 2) / 144) / sqrt(144 * pi)
    rem /= 1 - ((n + 1) / n) * exp(-(2 * (n - g.max()) + 1) / 144)
    w = coeff.reshape(-1) @ odd
    return w, ERROR * abs(w).sum() + abs(coeff).sum() * rem + 1e-11


def minors(raw):
    (a, b, c), (_, d, e), (_, _, f) = raw
    return [
        a,
        a * d - b * b,
        a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b,
    ]


def direct(q):
    w, err = pulse_weights()
    assert err < 0.2e-9
    z = [np.einsum("n,nij->ij", w, shifted(q, d)) for d in range(3)]
    blocks = []
    for sign in [1, -1]:
        b = np.rint(-1e9 * (z[0] + sign * z[1])).astype(int).tolist()
        # Rounding and two filter errors cost less than 1 per entry.
        # Use Python integers for the leading determinants.
        diag = [
            [a - 490 * (i == j) for j, a in enumerate(row)] for i, row in enumerate(b)
        ]
        assert min(minors(diag)) > 0
        blocks.append(dict(rounded=b, shifted_minors=minors(diag)))
    # This opposite result does not certify the entire comparison.
    v = np.array([0, 1, 1])
    control = v @ (z[0] + z[2]) @ v / 4
    assert control - 4 * err > 2.6e-6
    return dict(
        negative_blocks_in_billionths=blocks,
        weights_l1=round(float(abs(w).sum()), 6),
        unfiltered_in_billionths=np.rint(z[0] * 1e9).astype(int).tolist(),
        pair_two_slots_12_3_in_billionths=int(round(1e9 * control)),
    )


def report():
    q = records()
    raw = np.stack(
        [np.einsum("n,nij->ij", heat_weights(t), shifted(q, 0)) for t in (64, 196)]
    )
    return dict(
        input_sha256=sha256(RAW.read_bytes()).hexdigest(),
        widths=[64, 196],
        self_millionths=np.rint(raw.diagonal(axis1=1, axis2=2) * 1e6)
        .astype(int)
        .tolist(),
        write_frequency=third(q),
        spatial_generator=third(q, True),
        shifted_pulse=direct(q),
    )


if __name__ == "__main__":
    if len(sys.argv) == 2:
        check = extract(Path(sys.argv[1]))
        if RAW.exists():
            if json.loads(RAW.read_text()) != check:
                raise ValueError("different input")
        else:
            RAW.write_text(json.dumps(check) + "\n")
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
