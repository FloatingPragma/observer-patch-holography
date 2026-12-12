"""An area from short circulation returns, followed by two longer line records."""

import argparse
from hashlib import sha256
import json
from math import comb, pi, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.signal.windows import blackmanharris

from ..mechanism_record import screen_radius as source

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
PIN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
WINDOWS = (16, 32, 64, 128)
N = WINDOWS[-1] + 3
LONG = 65536


def checks():
    path = RUNS / "manifest.json"
    assert sha256(path.read_bytes()).hexdigest() == PIN
    manifest = json.loads(path.read_bytes())
    assert manifest["release"] == source.RELEASE
    hashes = {}
    for run in manifest["runs"]:
        if run["level"] not in (3, 4) or run["seed"] != source.SEED:
            continue
        checksum = sha256((RUNS / run["archive"]).read_bytes()).hexdigest()
        assert checksum == run["archive_sha256"]
        hashes[run["archive"]] = checksum
    assert len(hashes) == 2
    return dict(release=source.RELEASE, seed=source.SEED, manifest=PIN, archives=hashes)


def chart(level, kind):
    if kind == "torus":
        return source.torus(25 * 2 ** (level - 3)), [0, 1]
    c, _, s, _ = source.sphere(level, kind)
    return s, [i for i, col in enumerate(c.curl) if any(0 in c.seams[k] for k in col)][
        :2
    ]


def launch(s, indices, ticks, h):
    """Signed return at the driven rim for each neutral face launch."""
    gram = (s.curl.T @ s.curl).tocsr()
    k = (sparse.diags(h * h / s.areas) @ gram).tocsr()
    batch = len(indices)
    out = np.empty((ticks, batch))
    rows = gram[indices].tocoo()
    u = np.zeros((len(s.areas), batch))
    u[indices, np.arange(batch)] = 1.0
    v = np.zeros_like(u)
    for t in range(ticks):
        out[t] = np.bincount(
            rows.row, weights=rows.data * u[rows.col, rows.row], minlength=batch
        )
        v -= k @ u
        u += v
    return out


def calibrate(curl, initial, next_reading):
    """Infer all weights by diagonal returns alone. No step size or area input."""
    gram = (curl.T @ curl).tocsr()
    np.testing.assert_allclose(initial, gram.diagonal(), atol=1.0e-10)
    coeff = gram.multiply(gram).tocsc()
    d = sparse.linalg.spsolve(coeff, (initial - next_reading) / 2)
    assert np.all(d > 0)
    return d


def walk(m):
    w = np.zeros(N)
    for j in range(m + 1):
        k = m - 2 * j
        w[k if k >= 0 else -k - 1] = comb(m, j) / 2**m
    return w


def weights(m):
    return (walk(m) - 2 * walk(m + 1) + walk(m + 2)) * (2 * pi * 4 * comb(m + 4, 4))


def adjacent(a):
    x = np.array([4 / (m + 5) for m in WINDOWS])
    x = x.reshape((-1,) + (1,) * (a.ndim - 1))
    return (x[:-1] * a[1:] - x[1:] * a[:-1]) / (x[:-1] - x[1:])


def trace_area(curl, data):
    d = calibrate(curl, *data[:2])
    tr = data @ d
    w = np.stack([weights(m) for m in WINDOWS])
    return d, tr, w @ tr, adjacent(w) @ tr


def spectral_area(z):
    return np.stack(
        [2 * pi * 4 * comb(m + 4, 4) * z**3 * (1 - z) ** m for m in WINDOWS]
    )


def peaks(readings, threshold, stop):
    n = len(readings)
    raw = readings - readings.mean(axis=0)
    amplitudes = np.linalg.norm(
        np.fft.rfft(raw * blackmanharris(n, sym=False)[:, None], axis=0), axis=1
    )
    amp = amplitudes / amplitudes.max()
    bins = (
        np.flatnonzero(
            (amp[1:-1] >= threshold) & (amp[1:-1] > amp[2:]) & (amp[1:-1] >= amp[:-2])
        )
        + 1
    )
    bins = bins[(bins >= 8) & (bins * 2 * pi / n <= stop)]
    return bins, amp[bins]


def experiment(level, kind, h=1 / 3):
    s, idx = chart(level, kind)
    assert len(idx) == 2
    count = len(s.areas)
    data = np.hstack(
        [
            launch(s, list(range(i, min(i + 160, count))), N, h)
            for i in range(0, count, 160)
        ]
    )
    d, tr, raw, areas = trace_area(s.curl, data)
    assert np.all(areas > 0)
    # Longer records are interrogated only after fixing the short-record predictions.
    long = launch(s, idx, LONG, h)
    np.testing.assert_allclose(long[:N], data[:, idx], atol=1.0e-11, rtol=0.0)
    step = 2 * pi / LONG
    estimates = []
    for m, a in zip(WINDOWS[:-1], areas, strict=True):
        forecast = sqrt(8 * pi / a)
        stop = (1 + sqrt(3)) * forecast / 2
        early, _ = peaks(long[: LONG // 2], 1.0e-8, stop)
        bins, amp = peaks(long, 1.0e-6, stop)
        assert bins.size
        phi = bins * step

        def seed(w):
            return a * (1 - np.cos(w)).mean() / (4 * pi)

        estimates.append(
            dict(
                m=m,
                area=a,
                forecast=forecast,
                limit=stop,
                first_bins=early,
                bins=bins,
                amplitudes=amp,
                seed=seed(phi),
                one_bin=[seed(phi - step), seed(phi + step)],
                phase_seed=a * np.mean(phi**2) / (8 * pi),
            )
        )
    # Audit the observed amplitudes against diagonalization and remove low lines.
    np.testing.assert_allclose(d, h * h / (2 * s.areas), atol=1.0e-12, rtol=0.0)
    c = s.curl.multiply(h / np.sqrt(2 * s.areas))
    z = np.linalg.eigvalsh((c.T @ c).toarray())
    assert abs(z[0]) < 1.0e-12 and z[1] > 0 and z[-1] < 1
    z = z[1:]
    expected = spectral_area(z)
    np.testing.assert_allclose(raw, expected.sum(axis=1), rtol=1.0e-7)
    np.testing.assert_allclose(areas, adjacent(expected).sum(axis=1), rtol=1.0e-7)
    mult = 6 if kind == "torus" else 3
    for estimate, by_mode in zip(estimates, adjacent(expected), strict=True):
        a = estimate["area"]
        lo = np.arccos(1 - z[:mult])
        found = estimate["bins"] * step
        estimate["low_band_resolved"] = bool(
            len(found)
            and np.max(np.min(abs(lo[:, None] - found), axis=1)) < step
            and np.max(np.min(abs(lo[:, None] - found), axis=0)) < step
            and np.arccos(1 - z[mult]) > estimate["limit"]
        )
        drop = by_mode[mult:].sum()
        estimate.update(
            low_fraction=by_mode[:mult].sum() / a,
            removed=drop,
            seed_without_low=drop * z[:mult].mean() / (4 * pi),
        )
    size = 2 * s.areas.sum()
    return dict(
        name=s.name,
        step=h,
        home_rims=idx,
        faces=count,
        nominal_owners=round(size),
        observed_weights=[d.min(), d.max()],
        weighted_trace=tr,
        areas_before_correction=raw,
        audit_angles=np.arccos(1 - z[: mult + 1]),
        comparisons=estimates,
    )


def run():
    report = checks()
    results = []
    for level in (3, 4):
        for kind in ("registered", "full", "torus"):
            results.append(experiment(level, kind))
    results.append(experiment(3, "registered", 0.25))
    return dict(**report, windows=WINDOWS, short=N, long=LONG, banks=results)


def portable(x):
    if isinstance(x, dict):
        return {k: portable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return list(map(portable, x))
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.10g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def check(saved, fresh):
    if isinstance(saved, dict):
        assert saved.keys() == fresh.keys()
        for k, v in saved.items():
            check(v, fresh[k])
    elif isinstance(saved, list):
        for a, b in zip(saved, fresh, strict=True):
            check(a, b)
    elif isinstance(saved, float):
        assert np.isclose(saved, fresh, rtol=1.0e-6, atol=1.0e-9), (saved, fresh)
    else:
        assert saved == fresh


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    file = HERE / "record.json"
    data = portable(run())
    if args.write:
        file.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        check(json.loads(file.read_bytes()), data)
